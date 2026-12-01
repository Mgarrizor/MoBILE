"""Launch run_MOBILE.sh in a run folder, report its progress and judge the outcome."""

import fcntl
import hashlib
import json
import os
import re
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import threading
import time
from dataclasses import dataclass
from pathlib import Path

from .results import RunResult, write_manifest
from .rundir import OUTPUT_NAME, create_run_dir

FINISHED_LINE = "Program finished successfully"
COMPILE_RE = re.compile(r"Compile module (\S+)")
SPINUP_RE = re.compile(r"Spin-up convergence\s+([\d.]+)\s*<=\?\s*([\d.]+)")
INTEGRATE_RE = re.compile(r"Integrating\s*(\d+)\s*/\s*(\d+)\s*-\s*([\d.]+)\s*%")


def macos_sdk():
    """The path of the newest macOS SDK installed, from xcrun; None if there is none or this is not a Mac."""
    if sys.platform != "darwin":
        return None
    try:
        found = subprocess.run(["xcrun", "--show-sdk-path"], capture_output=True, text=True, timeout=20)
    except (OSError, subprocess.SubprocessError):
        return None
    path = found.stdout.strip()
    return path if found.returncode == 0 and os.path.isdir(path) else None


def run_environment(mobile, environ=None):
    """The environment of a run. On a Mac, gfortran looks for the SDK named after the macOS version, which the
    Command Line Tools may not have yet (linking then fails with "library 'System' not found"), so the SDK
    that is installed is given, unless SDKROOT is set."""
    env = {**(os.environ if environ is None else environ), "MOBILE": str(mobile), "GFORTRAN_UNBUFFERED_PRECONNECTED": "1"}
    if "SDKROOT" not in env and (sdk := macos_sdk()):
        env["SDKROOT"] = sdk
    return env


BUILT_LINE = "Running MoBILE"  # Written by mobile.sh once the model is built, just before it starts
LOCK_POLL_SECONDS = 0.2


class RunnerBusy(RuntimeError):
    """Another run is building the model from this MoBILE repository: mobile.sh modifies the shared src/ while
    it builds, so builds take turns. Once built, runs go on side by side."""


class RunCancelled(RuntimeError):
    """The run was cancelled while it waited for its turn to build, so it never started."""


@dataclass(frozen=True)
class Progress:
    stage: str               # compiling, initialising, spin-up, integrating
    message: str
    fraction: float | None   # Of the stage; None when it cannot be known in advance


class ProgressParser:
    """Turn the log lines of the scripts and the model into Progress events."""

    def __init__(self):
        self.spinup_year = 0

    def parse(self, line):
        if match := COMPILE_RE.search(line):
            return Progress("compiling", f"Compiling {match.group(1)}", None)
        if "Running MoBILE" in line:
            return Progress("initialising", "Initialising agents", None)
        if match := SPINUP_RE.search(line):
            self.spinup_year += 1
            return Progress(
                "spin-up",
                f"Spin-up year {self.spinup_year}: convergence {match.group(1)} (target {match.group(2)})",
                None,
            )
        if match := INTEGRATE_RE.search(line):
            current, total, percent = match.groups()
            return Progress("integrating", f"Day {current} of {total}", float(percent) / 100)
        return None


def _lines(stream):
    """Yield log lines from a binary stream; the model's progress line ends in a carriage return."""
    buffer = b""
    while chunk := os.read(stream.fileno(), 65536):
        buffer += chunk
        *complete, buffer = re.split(rb"[\r\n]", buffer)
        for line in complete:
            yield line
    if buffer:
        yield buffer


class BuildOnce:
    """Runs that share one model, e.g. those of an analysis or a calibration: the first to start builds it and keeps
    it at `binary`; the others wait for it, then run it as it is (mobile.sh -E), side by side. If the first could not
    build it, each builds its own as before. A model kept earlier, as by a resumed analysis, is used at once.

    For each attempt of a run: model = once.acquire(cancelled); a Runner(config, model) that builds (model None) gets
    on_built=once.keep; the run that built calls once.release() when it ends, built or not."""

    WAIT_SECONDS = 0.2  # How often a run waiting for the model checks whether it was cancelled

    def __init__(self, binary, on_kept=None):
        self.binary = Path(binary)
        self.on_kept = on_kept  # Called with the path of the model once kept, e.g. to record its checksum
        self._lock = threading.Lock()
        self._ready = threading.Event()
        self._claimed = False
        if self.binary.is_file():
            self._ready.set()

    def acquire(self, cancelled=lambda: False):
        """The model to run: its path, or None for a run that is to build one, or False if cancelled while waiting."""
        with self._lock:
            if not self._ready.is_set() and not self._claimed:
                self._claimed = True
                return None
        while not self._ready.wait(self.WAIT_SECONDS):
            if cancelled():
                return False
        return self.binary if self.binary.is_file() else None

    def keep(self, path):
        """on_built of the run that builds: keep a copy of its model for the others."""
        if not Path(path).is_file():
            return  # Not where mobile.sh leaves it: the others build their own
        self.binary.parent.mkdir(parents=True, exist_ok=True)
        temporary = self.binary.with_suffix(".tmp")
        shutil.copy2(path, temporary)
        temporary.replace(self.binary)
        if self.on_kept is not None:
            self.on_kept(self.binary)
        self._ready.set()

    def release(self):
        """The run that was to build has ended, built or not: the others go on."""
        self._ready.set()


# The netCDF library is not safe to call from several threads at once: work on netCDF files done while runs go on
# side by side, as making their run folders (which read the driving files), is done under this lock, one at a time.
NETCDF_LOCK = threading.RLock()


STOP_WAIT_SECONDS = 10.0  # stop_left: killed after half of it if still running after SIGTERM
RUN_PID = "run.pid"  # In a run folder while its scripts and model run: {pid, host, started} of their process group


def process_started(pid):
    """When a process started, in seconds since the epoch (to the second), or None if no such process runs."""
    try:
        found = subprocess.run(["ps", "-o", "lstart=", "-p", str(int(pid))], capture_output=True, text=True, timeout=10,
                               env={**os.environ, "LC_ALL": "C"}).stdout.split()
        return time.mktime(time.strptime(" ".join(found), "%a %b %d %H:%M:%S %Y")) if len(found) == 5 else None
    except (OSError, ValueError, subprocess.SubprocessError):
        return None


def write_pid(run_dir, pid):
    """Say in the run folder which process group runs it, so that it can be stopped if what started it dies."""
    try:
        (Path(run_dir) / RUN_PID).write_text(json.dumps({"pid": pid, "host": socket.gethostname(), "started": process_started(pid)}))
    except OSError:
        pass  # The run goes on: it only cannot be stopped this way


def _alive(group):
    try:
        os.killpg(group, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


def stop_left(run_dir):
    """Stop the scripts and model of a run folder if they still run on this computer although what started them died
    (e.g. a GUI closed or crashed while a calibration ran): they go on writing in the folder otherwise. By the process
    group in its RUN_PID file, only if it is still that one: its first process started when the file says, or is gone
    while others of its group still run (a group number is not given again while the group lives). Terminated, killed
    after STOP_WAIT_SECONDS / 2 if need be, and waited for. Returns whether a run was stopped; the file is removed."""
    path = Path(run_dir) / RUN_PID
    try:
        found = json.loads(path.read_text())
        group, host, started = int(found["pid"]), found.get("host"), found.get("started")
    except (OSError, ValueError, KeyError, TypeError):
        return False
    stopped = False
    if host == socket.gethostname() and _alive(group):
        now = process_started(group)
        if now is None or (started is not None and abs(now - started) <= 2):
            for sign in (signal.SIGTERM, signal.SIGKILL):
                try:
                    os.killpg(group, sign)
                except ProcessLookupError:
                    break
                except PermissionError:  # Not a process of this user; after the first signal, one that has ended (a zombie)
                    if sign == signal.SIGTERM:
                        return False
                    break
                until = time.time() + STOP_WAIT_SECONDS / 2
                while _alive(group) and time.time() < until:
                    time.sleep(0.05)
                if not _alive(group):
                    break
            stopped = True
    path.unlink(missing_ok=True)
    return stopped


class Runner:
    def __init__(self, config, prebuilt=None):
        """prebuilt: the path of a model already built from this MoBILE with the same setup (e.g. for the runs of
        an analysis, built once by its first run), run without building and so without the build lock."""
        self.config = config
        self.prebuilt = None if prebuilt is None else os.path.abspath(prebuilt)
        self._process = None
        self._cancelled = threading.Event()

    def _lock_path(self):
        key = hashlib.sha256(str(self.config.mobile).encode()).hexdigest()[:16]
        return os.path.join(tempfile.gettempdir(), f"mobile_{key}.lock")

    def run(self, name=None, on_progress=None, wait=False, on_built=None):
        """Run the model to the end and return a RunResult; a failed run is a status, not an exception.

        The repository is locked while the model is built. If another run is building, raise RunnerBusy, or
        with wait wait for it, unless the run is cancelled meanwhile (RunCancelled). on_built(path) is called with
        the model just built, once it is. A prebuilt model is run without building, and without the lock."""
        if self.prebuilt is not None:
            if self._cancelled.is_set():
                raise RunCancelled("Cancelled before it started")
            return self._run_locked(name, on_progress, lambda: None, None)
        with open(self._lock_path(), "w") as lock:
            while True:
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    if not wait:
                        raise RunnerBusy(f"Another run is building the model from {self.config.mobile}") from None
                if self._cancelled.wait(LOCK_POLL_SECONDS):
                    raise RunCancelled("Cancelled before the model was built")
            locked = [True]

            def release():
                if locked[0]:
                    fcntl.flock(lock, fcntl.LOCK_UN)
                    locked[0] = False

            try:
                return self._run_locked(name, on_progress, release, on_built)
            finally:
                release()

    def _run_locked(self, name, on_progress, release_lock, on_built):
        with NETCDF_LOCK:
            run_dir = create_run_dir(self.config, name, self.prebuilt)
        env = run_environment(self.config.mobile)
        parser = ProgressParser()
        finished = False
        started = time.time()
        with open(run_dir / "run.log", "wb") as log:
            self._process = subprocess.Popen(
                ["bash", "run_MOBILE.sh"],
                cwd=run_dir,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                start_new_session=True,  # Its own process group, so that cancel reaches make and mobile.out
            )
            write_pid(run_dir, self._process.pid)
            if self._cancelled.is_set():  # Cancelled while the run folder was made
                os.killpg(self._process.pid, signal.SIGTERM)
            for raw in _lines(self._process.stdout):
                log.write(raw + b"\n")
                log.flush()
                line = raw.decode("utf-8", errors="replace")
                if BUILT_LINE in line:
                    release_lock()  # Built: the next run can build while this one runs
                    if on_built is not None and self.prebuilt is None:
                        on_built(run_dir / OUTPUT_NAME / "mobile.out")
                        on_built = None
                finished = finished or FINISHED_LINE in line
                event = parser.parse(line)
                if event and on_progress:
                    on_progress(event)
            returncode = self._process.wait()
            self._process.stdout.close()
            (run_dir / RUN_PID).unlink(missing_ok=True)
        wall_seconds = time.time() - started

        # Exit codes do not tell: a bare STOP exits 0 and the scripts do not pass the model's status on
        output_path = run_dir / OUTPUT_NAME / f"{OUTPUT_NAME}.nc"
        if self._cancelled.is_set():
            status = "cancelled"
        elif finished and output_path.is_file():
            status = "finished"
        else:
            status = "failed"
        result = RunResult(
            status=status,
            run_dir=run_dir,
            output_path=output_path,
            returncode=returncode,
            wall_seconds=wall_seconds,
            spinup_years=parser.spinup_year,
        )
        write_manifest(self.config, result, self.prebuilt)
        return result

    def cancel(self):
        """Stop the running scripts, compiler and model. Safe to call from another thread."""
        process = self._process
        if process is None:
            self._cancelled.set()  # Still waiting for its turn to build: it will not start
            return
        if process.poll() is not None:
            return
        self._cancelled.set()
        os.killpg(process.pid, signal.SIGTERM)
        threading.Timer(5, self._kill, args=[process]).start()

    @staticmethod
    def _kill(process):
        if process.poll() is None:
            os.killpg(process.pid, signal.SIGKILL)
