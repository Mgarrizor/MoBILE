#!/bin/bash
#===============================================================================
# Runs an Optuna calibration round (CA_Optuna.py) from the calibration folder.
# Edit the settings below, then, from the calibration folder:
#     bash run_CA_Optuna.sh
# (prep_CA.sh copies this file there as run_CA_Optuna.sh)
#
# Writes, next to the study's database:
#     round_<name>.log                 Optuna's output
#     round_<name>_started.txt         start date
#     round_<name>_model_version.txt   MoBILE version (git describe) the round ran with
#
# Runs in the background (nohup) and keeps the Mac awake while it runs (caffeinate), so it survives closing the
# terminal. Follow it with:  tail -f round_<name>.log      Stop it with:  kill <PID printed below>
#===============================================================================

#----- Settings
name='griffin_r3'                       # Study name (also output/<name>/, best_trials/<name>/)
storage_name="sqlite:///${name}.db"     # Optuna storage
param_file=CA_params.txt                # Search space
driving_fields='driving_fields/'
N=200                                   # Trials (in total, when continuing a study)
nstartup=100                            # Random start-up trials before TPE
nseeds=1                                # Seeds per model run
nfreq=10                                # Snapshot / Pareto-front save frequency (trials)
ncores=4                                # Trials run at once (calibration parallelism)
load=auto                               # auto: start the study, or resume it if it exists; True: resume; False: DELETES it
keep=False                              # True: keep every run's output (large)
background=true                         # false: run in the foreground

python=${PYTHON:-python3}               # Interpreter: export PYTHON=... to override
if [ -z "${PYTHON}" ] && [ -x ~/myFolder/my_jupyter_311_env/bin/python3 ]; then
    python=~/myFolder/my_jupyter_311_env/bin/python3
fi

#----- Checks
if [ -z "${MOBILE}" ]; then
    echo 'Error: MOBILE is not set (export MOBILE=~/GitHub/MoBILE)'; exit 1
fi
if [ ! -f CA_Optuna.py ] || [ ! -f "${param_file}" ]; then
    echo "Error: run from the calibration folder (CA_Optuna.py and ${param_file} not found in $(pwd))"; exit 1
fi
if [ "${load}" = False ] && [ -f "${storage_name#sqlite:///}" ]; then
    echo "Warning: ${storage_name#sqlite:///} exists and load=False: study '${name}' in it will be DELETED."
    read -r -p 'Continue? [y/N] ' answer
    [ "${answer}" = y ] || exit 1
fi

# One OpenMP thread per model run: the parallelism is across runs (ncores)
export OMP_NUM_THREADS=1

#----- Run
date > round_${name}_started.txt
git -C "${MOBILE}" describe --always --dirty --tags > round_${name}_model_version.txt

cmd=("${python}" CA_Optuna.py --problem=${param_file} \
                              --njobs=${ncores} \
                              --ntrials=${N} \
                              --nstartup=${nstartup} \
                              --nseeds=${nseeds} \
                              --nsave=${nfreq} \
                              --load=${load} \
                              --keep=${keep} \
                              --name=${name} \
                              --sname=${storage_name} \
                              --dfields=${driving_fields})

echo "Study ${name}: ${N} trials, ${ncores} at once, ${nseeds} seed(s), model $(cat round_${name}_model_version.txt)"
echo "${cmd[*]}"

if ( $background ) ; then
    nohup "${cmd[@]}" > round_${name}.log 2>&1 &
    pid=$!
    caffeinate -i -w ${pid} &           # Keeps the Mac awake until that process ends
    echo "Running in the background, PID ${pid} -> round_${name}.log"
else
    caffeinate -i "${cmd[@]}" 2>&1 | tee round_${name}.log
fi

#===============================================================================
