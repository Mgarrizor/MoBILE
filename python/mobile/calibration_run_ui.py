"""The calibration card of the Calibration tab: the objectives added from the comparison above, what is calibrated (for
now the temperature offsets of chosen cells), how (sampler, trials, runs at a time), Run, Cancel and Resume, and the
progress: the objectives trial by trial and the best trial against the data (calibration_engine.py)."""

import asyncio
import itertools
import math
import os
from dataclasses import replace
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import netCDF4
import numpy as np
import pandas as pd
import xarray as xr
import plotly.graph_objects as go
from shiny import reactive, render, ui
from sqlalchemy.exc import SQLAlchemyError

from .calibration_engine import (
    OBJECTIVE, OLD_CALIBRATION, SAMPLER_LINKS, SAMPLERS, VIEW, CalibrationError, best_trials, calibration_label, calibrations_dir, create_calibration,
    is_running, list_calibrations, log_base, read_calibration, read_cluster, resolved, resumable, run_calibration, running_where,
    status_of,
    trial_band, trial_comparison,
    trial_folder, trials_table,
)
from .calibration_data import DataError, period_kind, read_observations
from .calibration_metrics import DIRECTIONS, ENSEMBLE, pair
from .calibration_model import DRIVER_PERIODS, DRIVERS, PEOPLE_OUTPUTS, driver_panel, validation_parts, validation_windows
from .calibration_results import FIGURES, ResultsError, beyond_limits, died_out, figure_help, log_objective, results_figure
from .calibration_steps import IN_CASES, STATISTICS
from .calibration_progress import DOING, DONE, TODO, anchor
from .cluster_ui import cluster_section, cluster_server
from .config import ConfigError
from .cells import cell_areas
from .driving import LAT_NAMES, LON_NAMES, climatology, first_name, open_field
from .layout import (
    HA_BELOW_ONE, OUTPUT_FLAGS, UNIT_LABELS, needed_outputs, output_label, output_switch_id, parameter_label, sections, with_tip,
)
from .plots import (
    CALIBRATION_WINDOW, VALIDATION_WINDOW, calibration_history_figure, comparison_figure, mark_windows, message_figure,
    regions_figure, send_figure,
)
from .region import region_ranges
from .runner import NETCDF_LOCK
from .shapes import ShapeError, areas, outlines, read_shapes
from .sensitivity import SampledParameter
from .sensitivity_runs import StudyState
from .outcome import run_name_problem

OPTIONAL_OUTPUTS = (("out_I_new", "the regime of each trial (epidemic or endemic) is not measured"),
                    ("out_vect", "the drivers of a trial cannot show the vector density"),
                    ("out_vecinfc", "the drivers of a trial cannot show the infective vector density"),
                    ("out_wpond", "the drivers of a trial cannot show the pond fraction"))  # Used if written
MAX_CELLS = 20  # Temperature offsets are calibrated for at most this many cells or regions
MAX_SIMULATED = 5000  # And the cells of the setup, grouped in regions or not, at most this many
REFRESH_SECONDS = 3  # How often the progress of a calibration is drawn again while it runs
ELSEWHERE_SECONDS = 30  # How often the list of calibrations is read again while one runs in another process


def calibration_run_card():
    return ui.card(
        ui.card_header("Calibration with Optuna"),
        ui.p("Runs the model many times with the setup applied in tab 1 and its HA and seed, the parameters of "
             "the sliders, each time with other values of what is calibrated, chosen by ",
             ui.a("Optuna", href="https://optuna.org/", target="_blank"),
             " from the trials before: every run is processed and compared with the data as each objective says, and Optuna "
             "looks for the values that do best on all the objectives together (the Pareto front).", class_="small text-muted mb-2"),
        anchor("objectives"),
        ui.h6("Objectives"),
        ui.output_ui("cal_objectives"),
        ui.input_switch("cal_validation", with_tip("Validation window", "Splits the period the model and the data share in two, "
                        "to test the calibrated model on years it did not see. Add a window to hold out more than one "
                        "stretch, e.g. an episode the calibration should not be pressed to fit, and the last years."), value=False),
        ui.panel_conditional("input.cal_validation", ui.div(
            ui.input_date_range("cal_validation_dates", "Validation window (first and last day)", format="yyyy-mm-dd", width="22rem"),
            ui.output_ui("cal_validation_more"),
            ui.input_action_button("cal_validation_add", "Add a validation window", class_="btn-sm btn-outline-secondary mb-2"),
            ui.output_ui("cal_windows"),
            ui.tags.ul(
                ui.tags.li(ui.tags.strong("Calibration window", style="color: #2e9e6b;"), ": the rest of the period the model and "
                           "the data share. The calibration uses only the data of these years: each trial is scored on them, and "
                           "Optuna chooses the next trials from those scores."),
                ui.tags.li(ui.tags.strong("Validation window", style="color: #8e5bd0;"), ": the years given here, at first the "
                           "last five. Their data are never used to calibrate: each trial is scored on them too, with the same "
                           "metrics, only to show how well it does on years left out (next to its calibration scores). With "
                           "several windows, each is scored on its own, numbered in date order (Validation 1, 2, …); they "
                           "may not overlap."),
                ui.tags.li("Both are cut before the steps of the Model and Data boxes, so e.g. a climatology objective is that of "
                           "the calibration window only. The Model and data card above gives the metrics of each window for its run."),
                class_="small text-muted mb-2"))),
        ui.input_switch("cal_observation", with_tip("Observational model", "Compares the data with the cases a trial's model "
                        "would have had reported, not with its cases: reported cases scatter around ρ̄ × the model's cases "
                        "(negative binomial, dispersion k), ρ̄ and k calibrated with the rest. Needs the outputs Agents per "
                        "cell and Humans per agent (tab 2), ticked when you turn it on."), value=False),
        ui.panel_conditional("input.cal_observation", ui.div(
            ui.layout_columns(
                ui.input_numeric("cal_obs_rho_low", "ρ̄ (reporting) from", value=0.05, min=0, max=1, step=0.01),
                ui.input_numeric("cal_obs_rho_high", "to", value=1.0, min=0, max=1, step=0.05),
                ui.input_numeric("cal_obs_k_low", "k (dispersion) from", value=0.5, min=0, step=0.5),
                ui.input_numeric("cal_obs_k_high", "to", value=50.0, min=0, step=5),
                ui.input_numeric("cal_obs_draws", "Draws per trial", value=OBSERVATION_DRAWS, min=20, step=100),
                col_widths=(3, 2, 3, 2, 2), fill=False,
            ),
            ui.tags.ul(
                ui.tags.li("Each trial draws its ρ̄ (the average share of the cases reported) and k (how much the reported "
                           "share varies from month to month: a coefficient of variation 1/√k) from these ranges, log-uniform. "
                           "Its model's monthly cases, counted in the model's own population (each day, the new cases per person "
                           "of each cell × its agents × its humans per agent, which growth changes), give the mean ρ̄ × cases of "
                           "a negative binomial, from which it draws as many reported series as asked, each processed exactly as "
                           "the data (÷ the data's N, then the objective's steps, its windows). Hence the outputs Agents per cell "
                           "and Humans per agent, which turning this on ticks in tab 2 (press Apply parameters & outputs there)."),
                ui.tags.li("An objective with the metric CRPS scores those draws against the data directly; the other metrics "
                           "compare the data with their median, month by month. The plots of a trial show the median and, "
                           "shaded, the band of the middle 95 % of the draws; the Pareto table gives ρ̄, k and the share of the "
                           "data within the band (coverage: about 95 % for a model consistent with the data)."),
                ui.tags.li("The band is a lower bound on the uncertainty: the months are drawn independently (a reporting error "
                           "that persists for years would widen it), and each trial has one seed (the model's own randomness is "
                           "not in it). The objectives need the observations as loaded with their population, a column N."),
                class_="small text-muted mb-2"))),
        anchor("what"),
        ui.h6("What to calibrate", class_="mt-2"),
        ui.input_switch("cal_offsets", with_tip("Temperature offsets", "A shift dT of the temperature of each cell, or region of "
                        "cells, ticked, e.g. for the temperature where people live within a coarse cell. They keep the order of their "
                        "mean temperatures (coolest first): the first gets dT₁, each next one a gap of at least 0 above the one "
                        "before, so no trial changes which is warmer."), value=True),
        ui.panel_conditional("input.cal_offsets", ui.div(
            ui.input_radio_buttons("cal_regions", None, {"cells": "One offset per cell", "boxes": "One offset per region: the cells "
                                   "in each box of"}, selected="cells", inline=True),
            ui.panel_conditional("input.cal_regions === 'boxes'", ui.input_numeric("cal_region_size", None, value=0.5, min=0.01, step=0.05,
                                                                                     width="7rem"), ui.span("degrees", class_="small ms-1")),
            class_="d-flex flex-wrap align-items-center gap-2"),
            ui.output_ui("cal_cells"), ui.output_ui("cal_regions_shapes_switch"), ui.div(id="cal_regions_map", style="min-height: 420px;"),
            ui.layout_columns(
            ui.input_numeric("cal_dt_low", "dT₁ from [°C]", value=-3.0, step=0.5),
            ui.input_numeric("cal_dt_high", "dT₁ to [°C]", value=3.0, step=0.5),
            ui.output_ui("cal_gap_inputs"),
            col_widths=(3, 3, 6), fill=False), ui.output_ui("cal_order_switch"),
            ui.input_switch("cal_trend", with_tip("Temperature trend", "One warming rate, in °C per decade, added to the offset of every "
                            "cell or region ticked, 0 in the middle of the period: it tilts the temperature series without changing "
                            "their means, so the gaps and the order stay as they are. Sampled within its range like the offsets."),
                            value=False),
            ui.panel_conditional("input.cal_trend", ui.layout_columns(
                ui.input_numeric("cal_trend_low", "Trend from [°C per decade]", value=-0.5, step=0.1),
                ui.input_numeric("cal_trend_high", "Trend to [°C per decade]", value=1.5, step=0.1),
                col_widths=(3, 3), fill=False)),
            ui.output_ui("cal_offset_equation")),
        ui.tags.strong(with_tip("Model parameters", "Tick a parameter to calibrate it within a range, sampled uniformly or "
                                "log-uniformly (for ranges over orders of magnitude), in the units of its slider; at first the range "
                                "of the slider. Those not ticked keep their slider value."), class_="small d-block mt-2"),
        ui.output_ui("cal_parameters"),
        ui.layout_columns(
            ui.div(
                ui.h6("Optuna"),
                ui.input_select("cal_sampler", ui.TagList("Sampler", kept()), {key: text.split(":")[0] for key, text in SAMPLERS.items()},
                                selected="tpe"),
                ui.output_ui("cal_sampler_info"),
                ui.input_numeric("cal_trials", ui.TagList("Trials", kept()), value=100, min=1, step=10),
                ui.input_numeric("cal_startup", ui.TagList(with_tip("Start-up trials", "Drawn at random before the sampler starts to "
                                 "learn from the trials done (TPE). At least as many as the runs at the same time where it runs (here, or "
                                 "on a cluster), or the first trials the sampler suggests learn from almost nothing. " + KEPT_TIP), kept()),
                                 value=10, min=1, step=1),
            ),
            ui.div(
                ui.h6("Runs"),
                ui.input_numeric("cal_seeds", ui.TagList(with_tip("Seeds per trial", "Each trial runs every seed, from the seed of tab 1 "
                                 "up; the objectives compare the median of the seeds, each processed. " + KEPT_TIP), kept()),
                                 value=1, min=1, step=1),
                ui.input_numeric("cal_threads", ui.TagList(with_tip("Threads per run", "CPU threads of each run, at first those of the "
                                 "setup. Results depend on the number: it is kept with the calibration, and a resumed one uses it too, "
                                 "here or on a cluster. On a LEONARDO DCGP node, 16 runs × 7 threads did best for Senegal 1998–2003 "
                                 "(9.85 M agents); other setups may differ."), kept()),
                                 value=1, min=1, step=1),
                ui.input_numeric("cal_parallel", ui.TagList(with_tip("Runs at the same time", "Each with the threads per run above. The "
                                 "model is built once, by the first run. On this computer only: not kept with the calibration, and a job "
                                 "on a cluster takes the runs at the same time of the Cluster settings."), local()),
                                 value=1, min=1, step=1),
                ui.input_text("cal_name", "Calibration name (optional)", placeholder="e.g. two_cells_dT"),
            ),
            ui.div(
                ui.h6("Run"),
                ui.output_ui("cal_run_summary"),
                ui.div(
                    ui.input_task_button("cal_run", "Run calibration", label_busy="Running…", class_="btn-primary flex-fill"),
                    ui.input_action_button("cal_cancel", "Cancel", class_="flex-fill", disabled=True),
                    ui.input_action_button("cal_create", with_tip("Create only", "Make the calibration without running it: "
                                           "to run it on a cluster (below), or later with Resume or `mobile calibrate`."),
                                           class_="flex-fill"),
                    class_="d-flex flex-wrap gap-2 mt-2",
                ),
            ),
            col_widths=(4, 4, 4), class_="mt-2",
        ),
        ui.output_ui("cal_run_status"),
        anchor("created"),
        ui.h6("Calibrations", class_="mt-3"),
        ui.p("The running one, or one chosen here: its trials are kept in its folder, and a cancelled one resumes where it stopped.",
             class_="small text-muted mb-1"),
        ui.layout_columns(
            ui.input_select("cal_previous", None, {}, width="100%"),
            ui.input_action_button("cal_resume", with_tip("Resume here", "Runs the trials left of the calibration chosen on this "
                                   "computer. One sent to a cluster runs there: submit a job in Run on LEONARDO (CINECA)."), class_="w-100 text-nowrap"),
            ui.input_action_button("cal_template", with_tip("Use as template", "Fills this card and the objectives with those of the "
                                   "calibration chosen (objectives, what to calibrate and its ranges, validation window, Optuna and runs), "
                                   "for a new calibration: change what you like, then Create only or Run calibration. The calibration "
                                   "chosen is not changed."), class_="w-100 text-nowrap"),
            col_widths=(6, 3, 3),
        ),
        ui.output_ui("cal_previous_info"),
        cluster_section(),
        ui.div(id="cal_history_plot", style="min-height: 380px;"),
        ui.output_ui("cal_log_choice"),
        ui.accordion(
            ui.accordion_panel(
                with_tip("Pareto front", "The trials no other trial beats on every objective: the best trade-offs between the "
                         "objectives (for one objective, the best trial), among those where transmission persisted. With a "
                         "validation window, each trial's scores on it follow, in grey: not used to choose the trials. Click "
                         "the title to fold or unfold the table."),
                ui.output_ui("cal_front_options"),
                ui.output_ui("cal_front"),
                value="front",
            ),
            id="cal_front_panel", open="front", class_="mt-2",
        ),
        ui.div(
            ui.h6(with_tip("A trial of the Pareto front", "One of the best trade-offs so far (the first of the front at first), "
                           "against the data of an objective; with the possible drivers of its run below it, to see how they "
                           "differ from where the calibration started."), class_="mb-1"),
            ui.output_ui("cal_best_choice"),
            ui.tags.strong(with_tip("Possible drivers", "Rainfall and temperature as the run of this trial read them, and the vector "
                                    "densities it gave (the mean over its simulated cells), each processed on its own and drawn below, "
                                    "within the periods the model and the data share. All the panels zoom together."), class_="small"),
            *[driver_controls(name, "cal_best_driver") for name in DRIVERS],
            ui.output_ui("cal_best_problem"),
            ui.div(id="cal_best_plot", style="min-height: 380px;"),
            class_="border rounded p-2 mt-3",
        ),
        ui.div(
            ui.h6(with_tip("Where the calibration started", "Its first trial, with no temperature offset when the ranges allow it, "
                           "processed and scored like every trial, against the same data as the trial above; with the possible "
                           "drivers of its run below it, to see what the calibration changes."), class_="mb-1"),
            ui.tags.strong(with_tip("Possible drivers", "Rainfall and temperature as the run of the start trial read them, and the "
                                    "vector densities it gave (the mean over its simulated cells), each processed on its own and drawn "
                                    "below, within the periods the model and the data share. All the panels zoom together."),
                           class_="small"),
            *[driver_controls(name, "cal_start_driver") for name in DRIVERS],
            ui.output_ui("cal_start_problem"),
            ui.div(id="cal_start_plot", style="min-height: 380px;"),
            class_="border rounded p-2 mt-3",
        ),
        ui.div(
            anchor("results"),
            ui.h6("Results", class_="mb-1"),
            ui.layout_columns(
                ui.input_select("cal_figure", "Figure", {kind: spec[0] for kind, spec in FIGURES.items()}, selected="distributions"),
                ui.output_ui("cal_figure_objective"),
                col_widths=(6, 6), fill=False,
            ),
            ui.panel_conditional("input.cal_figure === 'slice'",
                                 ui.input_switch("cal_figure_log", with_tip("Log scale", "The objective (the y axis) on a log "
                                                 "scale, to tell apart the best trials when a few poor ones stretch the axis. "
                                                 "Values at or below 0 cannot be drawn on it."), value=False)),
            ui.output_ui("cal_figure_help"),
            ui.div(id="cal_results_plot", style="min-height: 480px;"),
            class_="border rounded p-2 mt-3",
        ),
        class_="mt-3",
    )


def driver_controls(name, prefix="cal_driver"):
    """A row of choices for one possible driver: show it, into which periods, by which statistic, and as a climatology.
    The ids are {prefix}_{name}, {prefix}_{name}_period, _how and _climatology."""
    label, how = DRIVERS[name]
    return ui.layout_columns(
        ui.input_switch(f"{prefix}_{name}", label, value=False),
        ui.input_select(f"{prefix}_{name}_period", None, DRIVER_PERIODS, selected="month"),
        ui.input_select(f"{prefix}_{name}_how", None, {key: STATISTICS[key] for key in ("sum", "mean", "min", "max")}, selected=how),
        ui.input_switch(f"{prefix}_{name}_climatology", "Climatology by month", value=False),
        col_widths=(3, 3, 3, 3), fill=False, class_="align-items-center",
    )


def driver_choices(input, prefix="cal_driver"):
    """{name: (period, how, climatology)} of the drivers switched on."""
    return {name: (input[f"{prefix}_{name}_period"](), input[f"{prefix}_{name}_how"](), input[f"{prefix}_{name}_climatology"]())
            for name in DRIVERS if f"{prefix}_{name}" in input and input[f"{prefix}_{name}"]()}


def paired_span(data, labels):
    """(first, last) dates of the dated periods the model and the data share, or (None, None) for other shapes."""
    if data.shape != "dated":
        return None, None
    shared = set(labels)
    rows = [i for i in range(len(data)) if data.label(i) in shared]
    return (str(pd.Timestamp(data.index["start"].iloc[rows[0]]).date()), str(pd.Timestamp(data.index["end"].iloc[rows[-1]]).date()))


@lru_cache(maxsize=64)
def _observations_at(path, _stamp):
    return read_observations(path)


def _loaded(path):
    """The observations of a file, read again only when it changes."""
    return _observations_at(str(path), Path(path).stat().st_mtime_ns)


def _period_text(first, last):
    """e.g. '1980-01 to 1995-12' for whole months, else '1980-01-15 to 1995-12-14'."""
    first, last = pd.Timestamp(first), pd.Timestamp(last)
    if first.day == 1 and last == last + pd.offsets.MonthEnd(0):
        return f"{first:%Y-%m} to {last:%Y-%m}"
    return f"{first.date()} to {last.date()}"


VALIDATION_REMOVE = "Shiny.setInputValue('cal_validation_remove', {{id: {id}, at: Date.now()}}, {{priority: 'event'}})"


def typed_validation(input, extra):
    """The validation windows typed in the card if they are on: one (first, last) as before, several [[first, last], ...]
    in date order (as create_calibration takes them), or None if off. extra: [(id, (start, end) or None)] of the windows
    added under the first, each read from its dates (cal_validation_dates_<id>), or its start and end until those are
    drawn. Raises ValueError if a window is incomplete or backwards, or two overlap."""
    if not input.cal_validation():
        return None
    typed = [input.cal_validation_dates()]
    for id_, start in extra:
        name = f"cal_validation_dates_{id_}"
        typed.append(input[name]() if name in input else start)
    several = len(typed) > 1
    windows = []
    for dates in typed:
        if not dates or dates[0] is None or dates[1] is None:
            raise ValueError("Each validation window needs a first and a last day." if several else
                             "The validation window needs a first and a last day.")
        first, last = (str(day) for day in dates)
        if first > last:
            raise ValueError(f"The validation window {first} to {last} must start before it ends." if several else
                             "The validation window must start before it ends.")
        windows.append((first, last))
    windows.sort()
    for (first, last), (start, end) in zip(windows, windows[1:]):
        if start <= last:
            raise ValueError(f"The validation windows {first} to {last} and {start} to {end} overlap.")
    return windows[0] if not several else [list(window) for window in windows]


def next_window(windows, span):
    """(start, end) dates of a window added to the card: up to five years after the latest of the windows typed (each
    (first, last)), within span (the period the runs simulate); if there is no room after them, the five years before
    the earliest; the first year of span if there is no room before them either; None without span."""
    if span is None:
        return None
    first, last, day = pd.Timestamp(span[0]), pd.Timestamp(span[1]), pd.Timedelta(days=1)
    if windows:
        start = max(pd.Timestamp(window[1]) for window in windows) + day
        if start <= last:
            return start.date(), min(last, start + pd.DateOffset(years=5) - day).date()
    earliest = min((pd.Timestamp(window[0]) for window in windows), default=last + day)
    end = earliest - day
    if end < first:
        return first.date(), min(pd.Timestamp(span[1]), first + pd.DateOffset(years=1) - pd.Timedelta(days=1)).date()
    return max(first, end - pd.DateOffset(years=5) + pd.Timedelta(days=1)).date(), end.date()


def split_windows(data, period, validation):
    """How a calibration splits observations as loaded (dated or yearly), as each trial does: first cut to the period
    simulated (period: (first, last) dates, or None for all), then the validation windows (one (first, last), several
    [(first, last), ...], or None) taken out (calibration window) or each kept (its validation window); a value across an
    end of a window is in none. {"calibration": [(first, last, values)]: the stretches between the windows;
    "validation": [(first, last, values) or None] of each window in date order ([] without); "across": values in none};
    values counts those not missing. Raises DataError if nothing is in the period simulated."""
    from .calibration_data import select_window

    shared = select_window(data, *period) if period else data
    if shared.shape == "yearly":
        years = shared.index["year"].to_numpy()
        start = np.array([np.datetime64(f"{year}-01-01") for year in years])
        end = np.array([np.datetime64(f"{year}-12-31") for year in years])
    elif shared.shape == "dated":
        start, end = shared.index["start"].to_numpy().astype("datetime64[D]"), shared.index["end"].to_numpy().astype("datetime64[D]")
    else:
        raise DataError("only dated or yearly observations have a window in time")
    finite = np.isfinite(shared.values)

    def part(mask):
        if not mask.any():
            return None
        return str(pd.Timestamp(start[mask].min()).date()), str(pd.Timestamp(end[mask].max()).date()), int((mask & finite).sum())

    windows = sorted(validation_windows(list(validation) if validation else None))
    if not windows:
        return {"calibration": [part(np.ones(len(shared), dtype=bool))], "validation": [], "across": 0}
    insides, touched = [], np.zeros(len(shared), dtype=bool)
    for window in windows:
        first, last = (np.datetime64(pd.Timestamp(day).date(), "D") for day in window)
        if shared.shape == "yearly":  # Whole years, as the trials cut them
            first, last = (np.datetime64(f"{pd.Timestamp(day).year}-{'01-01' if k == 0 else '12-31'}") for k, day in enumerate(window))
        insides.append((start >= first) & (end <= last))
        touched |= (end >= first) & (start <= last)
    inside = np.logical_or.reduce(insides)
    # The stretches of the calibration window: runs of values touching no window
    free = ~touched
    stretches, k = [], 0
    while k < len(free):
        if free[k]:
            j = k
            while j + 1 < len(free) and free[j + 1]:
                j += 1
            mask = np.zeros(len(free), dtype=bool)
            mask[k:j + 1] = True
            stretches.append(part(mask))
            k = j + 1
        else:
            k += 1
    return {"calibration": stretches, "validation": [part(mask) for mask in insides],
            "across": int((touched & ~inside & finite).sum())}


COMPARED_UNITS = {"month": "months", "year": "years", "week": "weeks", "day": "days"}


def compared_parts(validation):
    """[(part, label)] of the parts a calibration with these validation windows scores: ("calibration", "calibration"),
    then ("validation", "validation") for one window, or ("validation_1", "validation 1"), … in date order; [] without."""
    if not validation:
        return []
    return [("calibration", "calibration"), *[(part, part.replace("_", " ")) for part in validation_parts(validation)]]


def compared_said(parts, unit="values"):
    """e.g. 'Compared: calibration 150 months (1982-06 to 2003-12) · validation 1: 60 months (1989-01 to 1993-12)' of
    [(label, labels of the values compared)], the labels as calibration_metrics.pair gives them, in order (the
    calibration's first and last around the windows); '' without parts. A filter's unreliable ends, cut, are not
    among them, which is why a part can start or end later than its window."""
    said = []
    for k, (label, labels) in enumerate(parts):
        what = f"{len(labels)} {unit} ({labels[0]} to {labels[-1]})" if labels else "none"
        said.append(f"{label} {what}" if k == 0 else f"{label}: {what}")
    return f"Compared: {' · '.join(said)}" if said else ""


def _years(parts):
    return sum((pd.Timestamp(last) - pd.Timestamp(first)).days + 1 for first, last, _ in parts) / 365.25


def windows_said(objectives, period, validation):
    """[(names, text, warnings, problems)] of how a calibration splits the observations of its objectives (those with
    the observations as loaded): one item for all if they split alike, else one per group of objectives. names is None
    for all; text e.g. 'Calibration: 1980-01 to 1995-12 (16 years, 192 values) · Validation: 1996-01 to 2003-12 (8
    years, 96 values)', with several windows 'Validation 1: …' in date order; warnings for the user to check; problems
    that stop the calibration. validation: one window (first, last), several [(first, last), ...], or None."""
    typed = sorted(validation_windows(list(validation) if validation else None))
    count = len(typed)
    said = {}
    for objective in objectives:
        if not objective.get("data_raw"):
            continue
        try:
            split = split_windows(_loaded(objective["data_raw"]), period, validation)
            key = (tuple(split["calibration"]), tuple(split["validation"]), split["across"])
        except (DataError, OSError, ValueError) as error:
            key = ("error", str(error))
        said.setdefault(key, []).append(objective["name"])
    items = []
    for key, names in said.items():
        who = None if len(said) == 1 else names
        if key[0] == "error":
            items.append((who, "", [], [f"{', '.join(names)}: {key[1]}, in the period simulated."]))
            continue
        calibration, windows, across = key
        warnings, problems = [], []
        years = _years(calibration)
        if calibration:
            text = (f"Calibration: {' and '.join(_period_text(f, l) for f, l, _ in calibration)} ({years:.3g} years, "
                    f"{sum(n for *_, n in calibration)} values)")
        else:
            text = "Calibration: none"
            problems.append(f"{', '.join(names)}: the validation window{'s leave' if count > 1 else ' leaves'} no values to "
                            "calibrate on.")
        for k, window in enumerate(windows):
            label = "Validation" + (f" {k + 1}" if count > 1 else "")
            if window:
                text += f" · {label}: {_period_text(*window[:2])} ({_years([window]):.3g} years, {window[2]} values)"
            else:
                text += f" · {label}: none"
                name = f"the validation window{f' {k + 1}' if count > 1 else ''}"
                start, end = (pd.Timestamp(day) for day in typed[k])
                if period and (start > pd.Timestamp(period[1]) or end < pd.Timestamp(period[0])):
                    problems.append(f"{name[0].upper()}{name[1:]} ({start.date()} to {end.date()}) lies outside the period simulated "
                                    f"({period[0]} to {period[1]}): extend the period (tab 1. Setup) to cover it, or move "
                                    f"the window.")
                else:
                    problems.append(f"{', '.join(names)}: no values within {name}, in the period simulated.")
        held = _years([window for window in windows if window])
        if held > years > 0:
            warnings.append(("The validation window is longer than the calibration window: is this the right way round? The dates "
                             "given are those of the validation window, kept out of the calibration.") if count == 1 else
                            ("The validation windows together are longer than the calibration window: is this the right way round? "
                             "The dates given are those of the validation windows, kept out of the calibration."))
        if across:
            warnings.append(f"{across} value{'s' if across > 1 else ''} across an end of "
                            f"{'the validation window' if count == 1 else 'a validation window'} "
                            f"{'are' if across > 1 else 'is'} in {'neither window' if count == 1 else 'no window'}.")
        items.append((who, text, warnings, problems))
    return items


LIMIT_LABELS = {  # The words of an objective's limit, by limit_kind
    "factor": "within ×", "typical_factor": "within ×", "at_least": "at least", "at_most": "within",
    "abs_at_most": "|bias| at most",
}
LIMIT_HELP = {
    "factor": "a trial whose model is off by more than this factor on average (the bias of the logs, either way) is kept "
              "off the front: e.g. 2 or 3",
    "typical_factor": "a trial whose model is off by more than this factor in root mean square (the RMSE of the logs: some "
                      "points may be further off) is kept off the front: e.g. 1.5 or 2",
    "at_least": "a trial below this is kept off the front: e.g. 0.5",
    "at_most": "a trial above this (its RMSE or CRPS) is kept off the front, in the units of the metric",
    "abs_at_most": "a trial whose bias is beyond this either way is kept off the front, in the units of the data",
}


def limit_kind(objective):
    """How the limit of an objective ({metric, steps}) is given: as a factor for a bias or an RMSE after a log ("factor",
    "typical_factor": the engine's log_base), else as the metric's own number: "at_least" for one maximised (a
    correlation), "abs_at_most" for a bias, "at_most" for the others."""
    if log_base(objective) is not None:
        return "factor" if objective["metric"] == "bias" else "typical_factor"
    if DIRECTIONS[objective["metric"]] == "maximize":
        return "at_least"
    return "abs_at_most" if objective["metric"] == "bias" else "at_most"


def limit_stored(objective, typed):
    """(the limit to store in an objective, as the engine reads it: in the metric's units, a factor f as its log in the
    base of the objective's log; None for no limit, a problem or None) of what is typed in the Limit field (None or ''
    for none)."""
    if typed is None or typed == "":
        return None, None
    if isinstance(typed, bool) or not isinstance(typed, (int, float)) or not math.isfinite(typed):
        return None, "The limit must be a number, or empty for none."
    kind = limit_kind(objective)
    if kind in ("factor", "typical_factor"):
        if typed <= 1:
            return None, "The limit is a factor above 1 (e.g. 2 for within ×2), or empty for none."
        return math.log(typed) / math.log(log_base(objective)), None
    if kind == "at_least":
        if not -1 < typed <= 1:
            return None, "A correlation's limit lies between -1 and 1 (e.g. 0.5), or is empty for none."
        return float(typed), None
    if typed <= 0:
        return None, "The limit must be above 0, or empty for none."
    return float(typed), None


def limit_shown(objective):
    """What to show in the Limit field for an objective's stored limit: the factor for one in log units, else the number."""
    limit = objective.get("limit")
    if limit is None:
        return None
    base = log_base(objective)
    return round(base ** limit, 4) if base is not None else limit


def limit_text(objective):
    """An objective's limit in words, e.g. 'within ×3', 'at least 0.5'; None without one."""
    if objective.get("limit") is None:
        return None
    return f"{LIMIT_LABELS[limit_kind(objective)]}{'' if '×' in LIMIT_LABELS[limit_kind(objective)] else ' '}{limit_shown(objective):g}"


def limits_said(objectives):
    """'Limits: Decadal_level within ×3; Correlation at least 0.5.' of the objectives with a limit, '' without."""
    said = [f"{o['name']} {limit_text(o)}" for o in objectives if o.get("limit") is not None]
    return f"Limits (beyond them a trial is kept off the front): {'; '.join(said)}." if said else ""


def infeasible_counts(record, rows):
    """(completed, died: those where transmission died out, {objective: trials beyond its limit} in the order of the
    objectives) of the trials of a calibration (rows of trials_table)."""
    completed = [row for row in rows if row["state"] == "COMPLETE"]
    died = sum(died_out(row.get("violation"), row.get("persistence"), row.get("limits")) for row in completed)
    beyond = {o["name"]: 0 for o in record["objectives"] if o.get("limit") is not None}
    for row in completed:
        for name in beyond_limits(row.get("limits")):
            beyond[name] = beyond.get(name, 0) + 1
    return len(completed), died, {name: count for name, count in beyond.items() if count}


def infeasible_notes(record, rows):
    """The notes under the Pareto table: the trials where transmission died out, and those beyond a limit, each kept off
    the front."""
    completed, died, beyond = infeasible_counts(record, rows)
    notes = []
    if died:
        notes.append(f"In {died} of the {completed} completed trials transmission died out (infeasible: kept out of the front, "
                     "and the sampler learns where that happens). Results › Epidemic or endemic shows them.")
    if beyond:
        by_name = {o["name"]: o for o in record["objectives"]}
        notes.append(f"{sum(1 for row in rows if row['state'] == 'COMPLETE' and beyond_limits(row.get('limits')))} of the "
                     f"{completed} completed trials are beyond a limit (infeasible: kept out of the front): "
                     + "; ".join(f"{name} ({limit_text(by_name[name]) if name in by_name else 'its limit'}) {count}"
                                 for name, count in beyond.items()) + ".")
    return notes


OBSERVATION_DRAWS = 500  # Reported series drawn per trial by the observational model, at first
OBSERVED_COLUMNS = (("p:obs_rho", "ρ̄ (reporting)"), ("p:obs_k", "k (dispersion)"))  # Of the observational model, in the table


def observation_said(observation):
    """The observational model of a calibration in words, e.g. 'Observational model: reported cases negative binomial
    around ρ̄ × the model's, ρ̄ 0.05–1 and k 0.5–50 (both calibrated, log-uniform), 500 draws per trial'; '' without."""
    if not observation:
        return ""
    return (f"Observational model: reported cases negative binomial around ρ̄ × the model's, ρ̄ {observation['rho'][0]:g}–"
            f"{observation['rho'][1]:g} and k {observation['k'][0]:g}–{observation['k'][1]:g} (both calibrated, log-uniform), "
            f"{observation['draws']} draws per trial")


OBSERVATIONAL = "the observational model"


def observation_outputs(observation):
    """{flag: ['the observational model']} for the outputs it needs (Agents per cell and Humans per agent: the people
    each cell stands for each day, which its counts of reported cases are drawn from), {} for off (None)."""
    return {flag: [OBSERVATIONAL] for flag in PEOPLE_OUTPUTS.values()} if observation else {}


def outputs_missing(needed, applied):
    """Why the outputs applied lack some that are needed ({flag: [names of what needs it]}), or None."""
    missing = [flag for flag in needed if flag not in applied]
    if not missing:
        return None
    who = {name for flag in missing for name in needed[flag]}
    whom = " and ".join(part for part, there in (("the objectives and views", bool(who - {OBSERVATIONAL})),
                                                  (OBSERVATIONAL, OBSERVATIONAL in who)) if there)
    return (f"{whom[0].upper()}{whom[1:]} {'needs' if who == {OBSERVATIONAL} else 'need'} "
            f"{', '.join(output_label(flag) for flag in missing)}, not among the outputs applied: tick "
            f"{'it' if len(missing) == 1 else 'them'} and press Apply parameters & outputs (tab 2. Parameters & SA).")


def observation_problems(observation, objectives):
    """What stops a calibration with this observational model ({rho, k, draws}, or None for off) and these objectives,
    as the engine checks it: the ranges, the draws, CRPS without it, and the observations' population (a column N)."""
    found = []
    if not observation:
        crps = [o["name"] for o in objectives if o.get("metric") in ENSEMBLE]
        if crps:
            found.append(f"{', '.join(crps)}: CRPS scores the reported series of the observational model: turn it on, or "
                         "choose another metric.")
        cases = [o["name"] for o in objectives if any(step.get("offset_unit") == IN_CASES for step in o.get("steps") or [])]
        if cases:
            found.append(f"{', '.join(cases)}: a log offset in cases on the model's side needs the observational model (the "
                         "model's reported cases and their population): turn it on, or take the offset in the values' units.")
        return found
    numbers = lambda pair: all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in pair)
    rho, k, draws = observation["rho"], observation["k"], observation["draws"]
    if not numbers(rho) or not 0 < rho[0] < rho[1] <= 1:
        found.append("ρ̄ (reporting) needs a range above 0 and at most 1, its low below its high.")
    if not numbers(k) or not 0 < k[0] < k[1]:
        found.append("k (dispersion) needs a range above 0, its low below its high.")
    if not isinstance(draws, int) or isinstance(draws, bool) or draws < 20:
        found.append("The observational model needs at least 20 draws per trial (500 at first).")
    old, unpeopled = [], []
    for objective in objectives:
        if not objective.get("data_raw"):
            old.append(objective["name"])
            continue
        try:
            if "N" not in _loaded(objective["data_raw"]).extra:
                unpeopled.append(objective["name"])
        except (DataError, OSError, ValueError):
            unpeopled.append(objective["name"])
    if old:
        found.append(f"The observational model needs the observations as loaded, which {', '.join(old)} lack: add "
                     f"{'it' if len(old) == 1 else 'them'} again.")
    if unpeopled:
        found.append(f"The observational model needs the observations' population (a column N), which "
                     f"{', '.join(unpeopled)} {'has' if len(unpeopled) == 1 else 'have'} not.")
    return found


def coverage_parts(record):
    """[(part, label)] of the parts a trial's coverage is kept for: the whole period, or the calibration window and each
    validation window; [] without the observational model."""
    if not record.get("observation"):
        return []
    validation = record.get("validation")
    if not validation:
        return [("whole", "")]
    parts = validation_parts(validation)
    return [("calibration", "calibration")] + [(part, "validation" if len(parts) == 1 else f"validation {k}")
                                               for k, part in enumerate(parts, start=1)]


def model_band(band, model):
    """(low, high) of a band of reported series (trial_band) on the values of the model series, as comparison_figure
    draws it over all the model's values (also where the data were cut); None without a band. Raises ValueError if it
    does not match the model series."""
    if band is None:
        return None
    low, _, high = band
    if len(low) != len(model.values) or len(high) != len(model.values):
        raise ValueError("its band of reported series does not match its model series")
    return np.asarray(low, dtype="f8"), np.asarray(high, dtype="f8")


def coverage_of(row, part, index):
    """The share of the data within the band of objective `index` in a part, for a trial; None if it has none."""
    shares = (row.get("coverage") or {}).get(part) or []
    return shares[index] if index < len(shares) else None


def trend_said(temperature):
    """e.g. 'Temperature trend in -0.5 to 1.5 °C per decade, 0 on 1991-12-31', of a calibration's temperature record."""
    low, high = temperature["trend"]
    centre = temperature.get("trend_centre")
    return f"Temperature trend in {low:g} to {high:g} °C per decade" + (f", 0 on {centre}" if centre else "")


def results_state(status, completed, n_trials, front, refreshed=None, limited=False):
    """(state, note) of the Results step: done only with a Pareto front once the calibration has finished; while it
    runs, or waits to be resumed, in progress like Run, the front said to be partial, as of the last Refresh for one
    on a cluster (refreshed: that time, ISO, or None)."""
    if not completed:
        return TODO, None
    finished = status == "finished"
    if completed >= 2 and front:
        if finished:
            return DONE, f"Pareto front of {front}"
        note = f"partial: Pareto front of {front} from {completed} of {n_trials} trials"
    else:
        note = ("no front: every trial infeasible (transmission died out, or beyond a limit)" if limited else
                "no front: transmission died out in all") if not front else f"{completed} completed trial{'s' if completed != 1 else ''}"
    if refreshed and not finished:
        note += f", as of the last Refresh ({pd.Timestamp(refreshed).to_pydatetime().astimezone():%d %b %H:%M})"
    return DOING, note


IDEAL = "ideal"  # Sorting the Pareto front by the distance to the ideal point
TREND = "trend"  # Sorting it by the temperature trend of the trials (dT_trend)
FRONT_FIRST = 10  # Trials of the Pareto front shown unless all are asked for


def ideal_distances(front, objectives):
    """{trial number: distance to the ideal point} of the trials of a Pareto front: each objective scaled from its best
    value on the front (0) to its worst (1), then the Euclidean distance over the objectives; 0 is best on all. The size
    of the bias (direction "zero") is lower the better, as stored. An objective with one value on the front adds 0."""
    values = np.array([row["values"] for row in front], dtype="f8").reshape(len(front), len(objectives))
    scaled = np.zeros_like(values)
    for k, objective in enumerate(objectives):
        column = values[:, k]
        best, worst = (column.max(), column.min()) if objective["direction"] == "maximize" else (column.min(), column.max())
        if worst != best:
            scaled[:, k] = (column - best) / (worst - best)
    return {row["number"]: float(distance) for row, distance in zip(front, np.sqrt((scaled**2).sum(axis=1)))}


def front_columns(record):
    """The columns the Pareto front can be sorted by: trial number, distance to the ideal, each objective (o0, …) and its
    score on each validation window (window_columns), each temperature offset (t0, …), the temperature trend (trend) and
    each model parameter (p:name)."""
    count = len(record["objectives"])
    return {"number", IDEAL, *[f"o{k}" for k in range(count)],
            *[key for keys, _ in window_columns(record) for key in keys],
            *([key for key, _ in OBSERVED_COLUMNS] if record.get("observation") else []),
            *[f"c:{part}:{k}" for part, _ in coverage_parts(record) for k in range(count)],
            *[f"t{k}" for k in range(len((record.get("temperature") or {}).get("means") or []))],
            *([TREND] if (record.get("temperature") or {}).get("trend") else []),
            *[f"p:{parameter['name']}" for parameter in record.get("parameters", [])]}


def window_columns(record):
    """[(keys, label)] of the validation windows of a calibration, in date order: keys of the column of each objective
    (v0, … for one window, as before; w1_0, … for window 1 of several) and the label of the window ("validation", or
    "validation 1", …); [] without."""
    count, windows = len(record["objectives"]), validation_windows(record.get("validation"))
    if len(windows) == 1:
        return [([f"v{k}" for k in range(count)], "validation")]
    return [([f"w{j}_{k}" for k in range(count)], f"validation {j}") for j in range(1, len(windows) + 1)]


def window_scores(record, row):
    """[scores or None] of a trial on each validation window of its calibration, in date order (as window_columns):
    user_attrs validation for one window, validation_windows for several; None for a window it has no scores on."""
    windows = validation_windows(record.get("validation"))
    if len(windows) == 1:
        return [row.get("validation")]
    by_part = {entry.get("part"): entry.get("values") for entry in row.get("validation_windows") or []}
    return [by_part.get(part) for part in validation_parts(record.get("validation"))] if windows else []


def comparison_choices(record):
    """{choice: label} of what a trial can be drawn against: the objectives ("0", "1", …), then the views pinned with the
    calibration ("v0", …), which are drawn but never optimised; older calibrations have none."""
    return ({str(k): o["name"] for k, o in enumerate(record["objectives"])}
            | {f"v{k}": f"{view['name']} (view)" for k, view in enumerate(record.get("views") or [])})


def comparison_choice(choice):
    """(OBJECTIVE or VIEW, index) of a choice of comparison_choices."""
    return (VIEW, int(choice[1:])) if choice.startswith("v") else (OBJECTIVE, int(choice))


def comparison_name(record, kind, index):
    """The name of an objective, or of a view with 'view, not optimised', for a title."""
    if kind == VIEW:
        return f"{record['views'][index]['name']} (view, not optimised)"
    return record["objectives"][index]["name"]


def front_key(found):
    """What the Pareto table shows of (record, rows, front), comparable: the same for a progress read again with no change
    to the front, different when a trial joins or leaves it (or, with infeasible trials, when one more is completed)."""
    if found is None:
        return None
    record, every, front = found
    completed = [row for row in every if row["state"] == "COMPLETE"]
    dead = sum(bool(row.get("infeasible")) for row in completed)
    shape = (tuple(o["name"] for o in record["objectives"]), repr(record.get("validation")),
             repr(record.get("temperature")), tuple(parameter["name"] for parameter in record.get("parameters", [])))
    rows = tuple((row["number"], tuple(row["values"]), tuple(tuple(scores or ()) for scores in window_scores(record, row)),
                  tuple(sorted((row.get("offsets") or {}).items())), tuple(sorted((row.get("params") or {}).items())),
                  repr(row.get("coverage")))
                 for row in front)
    return shape, rows, dead, len(completed) if dead else None


def sort_rows(front, column, descending, distances, record=None):
    """The trials of a Pareto front sorted by a column (front_columns), high to low or low to high; trials without a
    value (e.g. no validation score) last either way, and equal values by trial number. record: the calibration, for the
    columns of several validation windows (w1_0, …)."""
    def value(row):
        if column == "number":
            return row["number"]
        if column == IDEAL:
            return distances[row["number"]]
        if column.startswith("p:"):
            return row["params"].get(column[2:])
        if column.startswith("c:"):
            _, part, k = column.split(":")
            return coverage_of(row, part, int(k))
        if column == TREND:
            return row["offsets"].get("dT_trend")
        if column[0] == "w":
            j, k = (int(part) for part in column[1:].split("_"))
            scores = window_scores(record, row)[j - 1] if record is not None else None
            return (scores or [None] * (k + 1))[k]
        k = int(column[1:])
        if column[0] == "o":
            return row["values"][k]
        if column[0] == "v":
            return (row.get("validation") or [None] * (k + 1))[k]
        return row["offsets"].get(f"dT_{k + 1}")

    have = [row for row in front if value(row) is not None]
    rows = sorted(sorted(have, key=lambda row: row["number"]), key=value, reverse=descending)
    return rows + sorted((row for row in front if value(row) is None), key=lambda row: row["number"])


def windows_tags(items, empty="Add an objective to see the windows it gives."):
    """The windows of windows_said as small lines, each named in the colour of its bar in the plots."""
    if not items:
        return ui.p(empty, class_="small text-muted mb-1")
    lines = []
    for names, text, warnings, problems in items:
        pieces = []
        for k, piece in enumerate(text.split(" · ") if text else []):
            label, rest = piece.split(": ", 1)
            colour = CALIBRATION_WINDOW if label == "Calibration" else VALIDATION_WINDOW
            pieces += [" · "] if k else []
            pieces.append(ui.span(ui.tags.strong(label, style=f"color: {colour};"), f": {rest}"))
        if pieces:
            lines.append(ui.p(*([ui.tags.em(f"{', '.join(names)}: ")] if names else []), *pieces, class_="small mb-1"))
        lines += [ui.p(warning, class_="small text-warning-emphasis mb-1") for warning in warnings]
        lines += [ui.p(problem, class_="small text-danger mb-1") for problem in problems]
    return ui.div(*lines, class_="cal-windows")


def windows_text(items):
    """windows_said as plain text, for the pop-ups."""
    return " ".join(f"{(', '.join(names) + ': ') if names else ''}{text}." + "".join(f" {warning}" for warning in warnings)
                    for names, text, warnings, _ in items if text)


def period_of(period):
    """(first, last) dates of a setup's period ({start, end}), or None (all its driving data)."""
    return (str(period["start"]), str(period["end"])) if period else None


CALIBRATED_DISTRIBUTIONS = {"uniform": "Uniform", "loguniform": "Log-uniform"}


def _parameter_row(name, spec, value):
    """A checkbox to calibrate the parameter and, once ticked, how it is sampled and within which range."""
    use = f"input.cal_use_{name}"
    return ui.div(
        ui.div(ui.input_checkbox(f"cal_use_{name}", parameter_label(spec.get("label", name) + UNIT_LABELS.get(spec.get("display"), ""), spec),
                                 value=False), class_="sa-name"),
        ui.panel_conditional(use, ui.div(
            ui.input_select(f"cal_dist_{name}", None, CALIBRATED_DISTRIBUTIONS, selected="uniform"),
            ui.input_numeric(f"cal_low_{name}", None, value=float(f"{spec['min']:.4g}"), step="any"),
            ui.input_numeric(f"cal_high_{name}", None, value=float(f"{spec['max']:.4g}"), step="any"),
            class_="sa-fields")),
        ui.panel_conditional(f"!{use}", ui.span(f"Not calibrated: {value:.4g}, as on its slider", class_="small text-muted")),
        class_="sa-row",
    )


def offset_cells(config):
    """[{lat, lon, mean, people}] of the simulated cells of a setup (people, and temperature), with their mean temperature
    over its period and their people as the model counts them, the coolest first; or a str saying why not."""
    inputs = config.inputs
    try:
        pop = open_field(inputs["pop_file"], "pop_file")
        lon, lat = pop["lon"].values, pop["lat"].values
        ranges = region_ranges(lon, lat, config.region)
        (lon_first, lon_end), (lat_first, lat_end) = ranges if ranges is not None else ((0, len(lon)), (0, len(lat)))
        pop = pop.isel(lat=slice(lat_first, lat_end), lon=slice(lon_first, lon_end))
        populated = np.isfinite(pop.values) & (np.nan_to_num(pop.values) > 0)
        if populated.sum() > MAX_SIMULATED:
            return (f"The setup simulates {int(populated.sum()):,} cells: temperature offsets are for a region of at most "
                    f"{MAX_SIMULATED:,} cells. Choose a subregion in Setup.")
        # The people of each cell, with the cell areas of the model (from the population file, which open_field sorts)
        areas = xr.DataArray(cell_areas(inputs["pop_file"]), dims=("lat", "lon"),
                             coords={"lat": _file_axis(inputs["pop_file"], "lat"), "lon": _file_axis(inputs["pop_file"], "lon")})
        areas = areas.sortby(["lat", "lon"])
        people = (pop * areas.sel(lat=pop["lat"], lon=pop["lon"])).values
        period = config.period or {}
        mean = climatology(inputs["temp_file"], "temp_file", period.get("start"), period.get("end"))
        mean = mean.sel(lat=pop["lat"], lon=pop["lon"], method="nearest")
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as error:
        return f"The cells cannot be read: {error}"
    cells = []
    for i, j in zip(*np.nonzero(populated)):
        value = float(mean.values[i, j])
        if np.isfinite(value):
            cells.append({"lat": float(pop["lat"].values[i]), "lon": float(pop["lon"].values[j]), "mean": value,
                          "people": float(people[i, j])})
    return sorted(cells, key=lambda cell: cell["mean"]) or "The setup has no simulated cell with a temperature."


def _file_axis(path, axis):
    """The coordinate of a file as it is stored (cell_areas follows the file's order)."""
    with netCDF4.Dataset(path) as data:
        return np.asarray(data[first_name(LAT_NAMES if axis == "lat" else LON_NAMES, data.variables)][:], dtype="f8")


def regions(cells, size=None):
    """The units whose temperature is offset: each cell (size None), or regions, the cells in each box of `size` degrees
    (edges on multiples of it), as {lat, lon (the centre of the box), members, mean (weighted by people), people, label},
    the coolest first."""
    if not size:
        return [{**cell, "label": f"{cell['lat']:g}°N, {cell['lon']:g}°E"} for cell in cells]
    boxes = {}
    for cell in cells:
        key = (int(np.floor(cell["lat"] / size + 1e-9)), int(np.floor(cell["lon"] / size + 1e-9)))
        boxes.setdefault(key, []).append(cell)
    found = []
    for (row, column), inside in boxes.items():
        people = np.array([cell["people"] for cell in inside])
        means = np.array([cell["mean"] for cell in inside])
        lat, lon = round((row + 0.5) * size, 6), round((column + 0.5) * size, 6)
        found.append({"lat": lat, "lon": lon, "members": [{"lat": c["lat"], "lon": c["lon"]} for c in inside],
                      "mean": float(np.average(means, weights=people)) if people.sum() > 0 else float(means.mean()),
                      "people": float(people.sum()), "label": f"box at {lat:g}°N, {lon:g}°E ({len(inside)} cells)"})
    return sorted(found, key=lambda region: region["mean"])


KEPT_TIP = "Kept with the calibration: used wherever it runs, here or on a cluster."


def kept():
    """A neutral label after the title of a setting kept with the calibration (used wherever it runs)."""
    return ui.span("kept with the calibration", class_="badge rounded-pill text-bg-light border fw-normal ms-1",
                   style="font-size: 0.68rem;", title=KEPT_TIP)


def local():
    """An amber label after the title of a setting used on this computer only."""
    return ui.span("this computer", class_="badge rounded-pill fw-normal ms-1",
                   style="font-size: 0.68rem; background: #fff4d6; color: #8a5a00; border: 1px solid #e0a526;",
                   title="On this computer only: not kept with the calibration, and not used by a job on a cluster.")


REGION_SIZES = (0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.75, 0.8, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0)  # Tried for templates without one


def template_regions(record_cells, cells, size=None):
    """(size, ticked units) of the offsets of a template on the cells of the setup now: the size of its boxes (as kept,
    else the first of REGION_SIZES whose boxes have the same centres and cells), None for one offset per cell; and the
    set of (lat, lon) of its units. None if they cannot be matched (e.g. another setup)."""
    wanted = {(round(c["lat"], 6), round(c["lon"], 6)): sorted((round(m["lat"], 6), round(m["lon"], 6)) for m in c.get("members") or [])
              for c in record_cells}
    if not any(wanted.values()):
        here = {(round(c["lat"], 6), round(c["lon"], 6)) for c in cells}
        return (None, set(wanted)) if set(wanted) <= here else None
    for candidate in ((size,) if size else REGION_SIZES):
        units = {(round(u["lat"], 6), round(u["lon"], 6)): sorted((round(m["lat"], 6), round(m["lon"], 6)) for m in u["members"])
                 for u in regions(cells, candidate)}
        if all(units.get(key) == members for key, members in wanted.items()):
            return candidate, set(wanted)
    return None


def unique_name(name, taken):
    """name_2, name_3, ... : the first not taken."""
    k = 2
    while f"{name}_{k}" in taken:
        k += 1
    return f"{name}_{k}"


def _counted(offsets, parameters):
    """e.g. "2 offsets, 1 parameter", or "" for none."""
    return ", ".join(part for part in (f"{offsets} offset{'s' if offsets != 1 else ''}" if offsets else "",
                                      f"{parameters} parameter{'s' if parameters != 1 else ''}" if parameters else "") if part)


def _clock(seconds):
    seconds = int(round(seconds))
    return f"{seconds // 3600}:{seconds % 3600 // 60:02d}:{seconds % 60:02d}"


def calibration_run_server(input, output, session, setup, objectives, overrides, selected_output, not_applied, load_template, busy,
                           agents, ha, slider_setup, views, extra_windows, span):
    """The server side of the card. objectives() are those added in the comparison card, views() those pinned there (drawn,
    not optimised); overrides() and selected_output()
    the parameters and outputs applied, which every run of a calibration uses, and not_applied() why they cannot be used, or
    None; load_template(record) fills tabs 1 and 2 and HA from a calibration, and says what it did; busy() is true while a single run or an analysis goes on; slider_setup() the sliders, with their ranges and starts.
    Returns running() and cancel() for the rest of the app."""
    state = StudyState()

    @output(suspend_when_hidden=False)
    @render.ui
    def cal_parameters():
        sliders = slider_setup()
        groups = []
        for group, found in sections(sliders["sliders"]).items():
            rows = []
            for section, names in found.items():
                if section != group:
                    rows.append(ui.h6(section, class_="mt-2 mb-1 small fw-semibold"))
                rows += [_parameter_row(name, sliders["sliders"][name], sliders["defaults"][name]) for name in names]
            header = ui.div(ui.span("Sampled", class_="sa-dist"), ui.span("Minimum"), ui.span("Maximum"), class_="sa-head")
            groups.append(ui.accordion_panel(group, header, *rows))
        return ui.accordion(*groups, open=False, multiple=True)

    def chosen_parameters():
        """The parameters ticked, as typed: SampledParameter, in the units of their sliders."""
        found = []
        for name in slider_setup()["sliders"]:
            if f"cal_use_{name}" in input and input[f"cal_use_{name}"]():
                found.append(SampledParameter(name, input[f"cal_dist_{name}"](), input[f"cal_low_{name}"](), input[f"cal_high_{name}"]()))
        return found
    changed = reactive.value(0)
    last = reactive.value(None)  # The record of the last calibration run in this session, or "error"
    running_folder = reactive.value(None)
    to_select = reactive.value(None)
    template_pending = reactive.value(None)  # Of a template just used: {ticks, gap, ordered} for the controls drawn again
    cluster_server(input, output, session, lambda: input.cal_previous() or None, changed)

    @reactive.calc
    def cells():
        return offset_cells(setup())

    @reactive.calc
    def units():
        """The cells, or the regions, whose temperature can be offset; or a str saying why not."""
        found = cells()
        if isinstance(found, str):
            return found
        size = input.cal_region_size() if input.cal_regions() == "boxes" else None
        if input.cal_regions() == "boxes" and not (isinstance(size, (int, float)) and size > 0):
            return "Give the size of the boxes, in degrees."
        found = regions(found, size)
        if len(found) > MAX_CELLS:
            what = "regions" if size else "cells"
            return (f"The setup has {len(found):,} {what} to offset: at most {MAX_CELLS} can be calibrated. "
                    + ("Use larger boxes, or a subregion in Setup." if size else "Use regions (boxes of cells), or a subregion in Setup."))
        return found

    @render.ui
    def cal_cells():
        found = units()
        if isinstance(found, str):
            return ui.p(found, class_="small text-warning-emphasis")
        boxes = input.cal_regions() == "boxes"
        with reactive.isolate():
            pending = template_pending() or {}
            ticks = pending.get("ticks")  # Of a template just used, once
            if ticks is not None:
                template_pending.set({key: value for key, value in pending.items() if key != "ticks"})
        rows = [ui.tags.tr(ui.tags.td(ui.input_checkbox(f"cal_cell_{i}", None,
                                                        value=True if ticks is None else (round(unit["lat"], 6), round(unit["lon"], 6)) in ticks)),
                           ui.tags.td(unit["label"]),
                           ui.tags.td(f"{unit['mean']:.2f} °C"), ui.tags.td(f"{unit['people']:,.0f}"))
                for i, unit in enumerate(found)]
        mean = "Mean temperature where people live (setup period)" if boxes else "Mean temperature (setup period)"
        return ui.div(
            ui.tags.table(ui.tags.thead(ui.tags.tr(ui.tags.th(""), ui.tags.th("Region" if boxes else "Cell"), ui.tags.th(mean),
                                                   ui.tags.th("People"))),
                          ui.tags.tbody(*rows), class_="table table-sm small mb-1"),
            ui.p("From the coolest to the warmest" + (", by the mean of their cells weighted by people. The cells of a region share "
                 "its offset, and keep their differences" if boxes else "") + ". With one ticked, only its offset dT₁ is calibrated; "
                 "with more, the first ticked gets dT₁ and each next one a gap above the one before, so the order is kept in every "
                 "trial. Those not ticked keep the temperatures of the file.", class_="small text-muted mb-1"),
        )

    def chosen_cells():
        found = units()
        if isinstance(found, str):
            return []
        return [unit for i, unit in enumerate(found) if f"cal_cell_{i}" in input and input[f"cal_cell_{i}"]()]

    @render.ui
    def cal_regions_shapes_switch():
        """The outlines of the shapefile of the applied setup on the map of the regions, if it has one."""
        if not setup().shapes:
            return None
        with reactive.isolate():
            on = input.cal_regions_shapes() if "cal_regions_shapes" in input else False
        return ui.input_switch("cal_regions_shapes", with_tip("Shapefile", "The areas of the shapefile of the applied setup, as named "
                               "and merged in Setup, over the cells: to see how the regions sit against them."), value=on)

    @reactive.calc
    def setup_outlines():
        choice = setup().shapes
        if not choice:
            return None
        try:
            return outlines(areas(read_shapes(choice["file"]), choice.get("name"), choice.get("merge")))
        except (ShapeError, OSError):
            return None

    @reactive.effect
    async def draw_regions_map():
        """The simulated cells coloured by the region they are in, ticked or not: to check the regions before running."""
        found, every = units(), cells()
        if not input.cal_offsets() or isinstance(found, str) or isinstance(every, str):
            await send_figure(session, "cal_regions_map", message_figure("The cells and regions to offset are drawn here."))
            return
        ticked = {id(unit) for unit in chosen_cells()}
        shown_shapes = setup_outlines() if "cal_regions_shapes" in input and input.cal_regions_shapes() else None
        await send_figure(session, "cal_regions_map", regions_figure(every, found, [id(unit) in ticked for unit in found],
                                                                     input.cal_region_size() if input.cal_regions() == "boxes" else None,
                                                                     shown_shapes))

    def keep_order():
        return input.cal_keep_order() if "cal_keep_order" in input else True

    def gaps_needed():
        return input.cal_offsets() and len(chosen_cells()) > 1 and keep_order()

    @render.ui
    def cal_order_switch():
        """With two or more cells or regions: whether their order is kept (dT₁ and gaps) or each offset sampled on its own."""
        if not input.cal_offsets() or len(chosen_cells()) < 2:
            return None
        with reactive.isolate():
            on = keep_order()
            pending = template_pending() or {}
            if "ordered" in pending:  # As in a template just used
                on = pending["ordered"]
                template_pending.set({key: value for key, value in pending.items() if key != "ordered"})
        unit = "regions" if input.cal_regions() == "boxes" else "cells"
        return ui.input_switch("cal_keep_order", with_tip(f"Keep the order of the {unit}", f"On: the {unit} stay in the order of their "
                               "mean temperatures in every trial (dT₁ and gaps of at least 0). Off: each offset is sampled on its own, "
                               "within the range of dT₁, so their order can change: to explore combinations the order rules out."),
                               value=on)

    @render.ui
    def cal_gap_inputs():
        """The range of the gaps, only with two cells or more ticked; keeping what was typed."""
        if not gaps_needed():
            return None
        with reactive.isolate():
            low = input.cal_gap_low() if "cal_gap_low" in input else 0.0
            high = input.cal_gap_high() if "cal_gap_high" in input else 5.0
            pending = template_pending() or {}
            if pending.get("gap"):  # Of a template just used, once
                low, high = pending["gap"]
                template_pending.set({key: value for key, value in pending.items() if key != "gap"})
        return ui.layout_columns(ui.input_numeric("cal_gap_low", "Gap from [°C]", value=low, min=0, step=0.5),
                                 ui.input_numeric("cal_gap_high", "Gap to [°C]", value=high, min=0, step=0.5), col_widths=(6, 6), fill=False)

    @render.ui
    def cal_offset_equation():
        """How the offsets are made from what is sampled, in general and with the cells ticked."""
        ticked = chosen_cells()
        if not input.cal_offsets() or not ticked:
            return None
        T = lambda k: ui.TagList("T̄", ui.tags.sub(str(k)))  # noqa: E731  The mean of cell k
        dT = lambda k: ui.TagList("dT", ui.tags.sub(str(k)))  # noqa: E731
        gap = lambda k: ui.TagList("gap", ui.tags.sub(str(k)))  # noqa: E731
        unit = "region" if input.cal_regions() == "boxes" else "cell"
        trend = ui.TagList(" + ", dT("trend"), " × (decades from the middle of the period), ", dT("trend"), " sampled within its range "
                           "and the same for all: the series tilt, their means over the period stay") if input.cal_trend() else ""
        if input.cal_regions() == "boxes":
            daily = ui.p("Each day t, every cell c of region k gets the temperature of the file plus the offset of its region: T",
                         ui.tags.sub("c"), "(t) + ", dT("k"), trend, ".", class_="mb-1")
        else:
            daily = ui.p("Each day t, cell k gets the temperature of the file plus its offset: T", ui.tags.sub("k"), "(t) + ", dT("k"), trend,
                         ".", class_="mb-1")
        if len(ticked) == 1:
            return ui.div(daily, ui.p(dT(1), f" is sampled within its range: one {unit}, no order to keep.", class_="mb-0"),
                          class_="small text-muted border rounded p-2 mb-2")
        if not keep_order():
            return ui.div(daily, ui.p(f"Each {unit}'s ", dT("k"), " is sampled on its own within the range of ", dT(1),
                                      f" (the boxes above): the order of the {unit}s can change from one trial to another.",
                                      class_="mb-0"), class_="small text-muted border rounded p-2 mb-2")
        def difference(k):
            value = ticked[k - 1]["mean"] - ticked[k]["mean"]
            return f" {'−' if value < 0 else '+'} {abs(value):.2f} °C"

        here = [ui.tags.li(dT(k + 1), " = ", dT(k), " + ", gap(k + 1), difference(k),
                           f"   ({ticked[k]['label']}, mean {ticked[k]['mean']:.2f} °C, after {ticked[k - 1]['label']}, mean "
                           f"{ticked[k - 1]['mean']:.2f} °C)")
                for k in range(1, len(ticked))]
        return ui.div(
            daily,
            ui.p(f"The {'regions' if input.cal_regions() == 'boxes' else 'cells'} ticked, from the coolest to the warmest by their "
                 "means ", T("k"), " over the setup period" + (" (of their cells, weighted by people; every cell of a region gets "
                 "its offset)" if input.cal_regions() == "boxes" else "") + ": ", dT(1),
                 f" is sampled, and for each next {unit} k ≥ 2 a ", gap("k"), " ≥ 0, with", class_="mb-1"),
            ui.p(T("k"), " + ", dT("k"), " = ", T("k−1"), " + ", dT("k−1"), " + ", gap("k"), ui.tags.br(), "so  ", dT("k"), " = ",
                 dT("k−1"), " + ", gap("k"), " − (", T("k"), " − ", T("k−1"), ")", class_="mb-1 text-center", style="font-size: 1.05em;"),
            ui.p(f"{unit.capitalize()} k then stays at least as warm as {unit} k−1 in every trial. With the {unit}s ticked:", class_="mb-1"),
            ui.tags.ul(*here, class_="mb-0"),
            class_="small text-muted border rounded p-2 mb-2",
        )

    def gap_range():
        return (input.cal_gap_low(), input.cal_gap_high()) if gaps_needed() and "cal_gap_low" in input else (0.0, 5.0)

    @render.ui
    def cal_sampler_info():
        key = input.cal_sampler()
        return ui.p(SAMPLERS[key].split(":", 1)[1].strip(), " ", ui.a("Optuna documentation", href=SAMPLER_LINKS[key], target="_blank"),
                    class_="small text-muted")

    @reactive.effect
    def default_threads():
        ui.update_numeric("cal_threads", value=setup().run["threads"])

    def threads():
        value = input.cal_threads()
        return value if isinstance(value, int) and value >= 1 else None

    @reactive.effect
    def default_parallel():
        """As many runs at a time as fit in the cores with the threads per run."""
        if threads():
            ui.update_numeric("cal_parallel", value=max(1, (os.cpu_count() or 1) // threads()))

    def validation():
        """The validation windows if they are on (typed_validation: one (first, last), or several), None if off; raises
        ValueError if one is incomplete or backwards, or two overlap."""
        return typed_validation(input, extra_windows())

    window_ids = itertools.count(2)  # The ids of the windows added: never used twice, so no input keeps an old value

    @reactive.effect
    @reactive.event(input.cal_validation_add)
    def add_window():
        """One more validation window under the others, at first up to five years after the latest (else before the
        earliest), within the period the runs simulate."""
        with reactive.isolate():
            typed = [input.cal_validation_dates()]
            for id_, start in extra_windows():
                name = f"cal_validation_dates_{id_}"
                typed.append(input[name]() if name in input else start)
            extra_windows.set([*extra_windows(), (next(window_ids), next_window([t for t in typed if t and None not in t],
                                                                                window_bounds()))])

    def window_bounds():
        """(first, last) dates the validation windows can take: the period the calibration's runs simulate (tab 1), or,
        without one (all the driving data), the period the run loaded and the observations share; None if neither."""
        return period_of(setup().period) or span()

    @reactive.effect
    @reactive.event(input.cal_validation_remove)
    def remove_window():
        gone = (input.cal_validation_remove() or {}).get("id")
        extra_windows.set([(id_, start) for id_, start in extra_windows() if id_ != gone])

    @render.ui
    def cal_validation_more():
        """The validation windows added under the first, each with its dates as typed (kept when one is removed)."""
        rows, added = [], extra_windows()
        with reactive.isolate():  # The dates as typed, read only to draw the windows again as they are
            bounds = window_bounds()
            for id_, start in added:
                name = f"cal_validation_dates_{id_}"
                dates = input[name]() if name in input and input[name]() else start
                rows.append(ui.div(
                    ui.input_date_range(name, "Another validation window (first and last day)", start=dates[0] if dates else None,
                                        end=dates[1] if dates else None, min=bounds[0] if bounds else None,
                                        max=bounds[1] if bounds else None, format="yyyy-mm-dd", width="22rem"),
                    ui.tags.button("Remove", class_="btn btn-sm btn-outline-secondary py-0 mb-3",
                                   onclick=VALIDATION_REMOVE.format(id=id_)),
                    class_="d-flex align-items-end gap-2"))
        return ui.TagList(*rows) if rows else None

    def observation():
        """The observational model as the card says ({rho, k, draws}, as create_calibration takes it), or None if off."""
        if not input.cal_observation():
            return None
        draws = input.cal_obs_draws()
        return {"rho": [input.cal_obs_rho_low(), input.cal_obs_rho_high()], "k": [input.cal_obs_k_low(), input.cal_obs_k_high()],
                "draws": int(draws) if isinstance(draws, float) and draws.is_integer() else draws}

    @reactive.effect
    @reactive.event(input.cal_observation, ignore_init=True)
    def tick_people_outputs():
        """Turning the observational model on ticks the outputs it needs in tab 2 (to be applied there); off leaves them."""
        if not input.cal_observation():
            return
        ticked = [flag for flag in observation_outputs(True) if not input[output_switch_id(flag)]()]
        for flag in ticked:
            ui.update_switch(output_switch_id(flag), value=True)
        if ticked:
            ui.notification_show(f"Ticked {' and '.join(output_label(flag) for flag in ticked)} in tab 2 (2. Parameters & SA): "
                                 "the observational model needs them. Press Apply parameters & outputs there.", type="message")

    def problems():
        found = []
        if not objectives():
            found.append("Add at least one objective (in Model and data, above).")
        needed, unknown = needed_outputs([*objectives(), *views()])
        if unknown:
            found.append(f"{', '.join(unknown)}: {'its variable is' if len(unknown) == 1 else 'their variables are'} not written by "
                         f"any output of the model.")
        for flag, names in observation_outputs(input.cal_observation()).items():
            needed.setdefault(flag, []).extend(names)
        missing = outputs_missing(needed, selected_output())
        if missing:
            found.append(missing)
        elif not_applied():
            found.append(not_applied())
        try:
            if validation() is not None:
                old = [o["name"] for o in objectives() if not o.get("data_raw")]
                if old:
                    found.append(f"A validation window needs the observations as loaded, which {', '.join(old)} lack: add "
                                 f"{'it' if len(old) == 1 else 'them'} again.")
                found += [problem for *_, said in windows() for problem in said]
        except ValueError as error:
            found.append(str(error))
        found += observation_problems(observation(), objectives())
        if observation() and setup().ecology:
            found.append("The observational model turns the model's cases into reported ones: vector ecology only models no "
                         "people, so no cases. Turn it off, and compare the vector or water outputs.")
        parameters = chosen_parameters()
        for parameter in parameters:
            low, high = parameter.low, parameter.high
            if not all(isinstance(value, (int, float)) for value in (low, high)) or low >= high:
                found.append(f"{parameter.name}: its minimum must be below its maximum.")
            elif parameter.distribution == "loguniform" and low <= 0:
                found.append(f"{parameter.name}: a log-uniform range needs a minimum above 0.")
        if not input.cal_offsets():
            if not parameters:
                found.append("Nothing to calibrate: turn on Temperature offsets, or tick model parameters.")
            return found + counts_problems()
        if not chosen_cells():
            found.append("Tick at least one cell or region to calibrate its temperature offset, or turn the offsets off.")
        low, high = input.cal_dt_low(), input.cal_dt_high()
        if not all(isinstance(value, (int, float)) for value in (low, high)) or low >= high:
            found.append("dT₁ needs a low below its high.")
        if gaps_needed():
            gap_low, gap_high = gap_range()
            if not all(isinstance(value, (int, float)) for value in (gap_low, gap_high)) or not 0 <= gap_low < gap_high:
                found.append("The gaps need a low of at least 0, below their high.")
        if input.cal_trend():
            low, high = input.cal_trend_low(), input.cal_trend_high()
            if not all(isinstance(value, (int, float)) for value in (low, high)) or low >= high:
                found.append("The temperature trend needs a low below its high.")
        return found + counts_problems()

    def counts_problems():
        found = []
        for key, label in (("cal_trials", "Trials"), ("cal_startup", "Start-up trials"), ("cal_seeds", "Seeds per trial"),
                           ("cal_threads", "Threads per run"), ("cal_parallel", "Runs at the same time")):
            if not isinstance(input[key](), int) or input[key]() < 1:
                found.append(f"{label} must be a positive whole number.")
        return found

    @reactive.calc
    def windows():
        """How the calibration as the card says splits the observations of the objectives (windows_said)."""
        return windows_said(objectives(), period_of(setup().period), validation())

    @render.ui
    def cal_windows():
        """The calibration and validation windows as they will be used, as the dates are typed."""
        try:
            return windows_tags(windows())
        except ValueError as error:  # The dates are not complete yet
            return ui.p(str(error), class_="small text-muted mb-1")

    def record_windows(folder):
        """The windows of a stored calibration, as plain text ('' if it cannot be read)."""
        try:
            record = read_calibration(folder)
            return windows_text(windows_said(resolved(folder, record)["objectives"], period_of(record["setup"].get("period")),
                                             record.get("validation")))
        except (OSError, ValueError, KeyError):
            return ""

    @render.ui
    def cal_run_summary():
        found = problems()
        if found:
            return ui.div(*[ui.p(problem, class_="small text-danger mb-1") for problem in found])
        trials, seeds, parallel = input.cal_trials(), input.cal_seeds(), input.cal_parallel()
        offsets = len(chosen_cells()) if input.cal_offsets() else 0
        per_run, cores = threads(), os.cpu_count() or 1
        if parallel * per_run > cores:
            use = ui.p(f"{parallel} at a time × {per_run} threads = {parallel * per_run} threads, more than the {cores} cores of this "
                       f"computer: the runs slow each other down. Use at most {max(1, cores // per_run)} at a time.",
                       class_="small text-warning-emphasis mb-1")
        else:
            use = ui.p(f"{parallel} at a time × {per_run} thread{'s' if per_run > 1 else ''} = {parallel * per_run} of the {cores} cores "
                       "of this computer.", class_="small text-muted mb-1")
        startup = input.cal_startup()
        few = None
        if input.cal_sampler() == "tpe" and isinstance(startup, int) and isinstance(parallel, int) and startup < parallel:
            few = ui.p(f"{startup} start-up trials, fewer than the {parallel} runs at the same time: the sampler would suggest "
                       f"trials while almost none have ended. Use at least {parallel}; on a cluster, at least its runs at the same "
                       "time (e.g. 16 on a LEONARDO DCGP node).", class_="small text-warning-emphasis mb-1")
        written = [output_label(flag) for flag in selected_output()]
        unused = [f"without {output_label(flag)}, {what}" for flag, what in OPTIONAL_OUTPUTS if flag not in selected_output()]
        outputs = ui.p(f"Each run writes the outputs applied: {', '.join(written) or 'none'} (and rainfall and temperature)."
                       + (f" {'; '.join(unused).capitalize()}." if unused else ""), class_="small text-muted mb-1")
        return ui.TagList(ui.p(f"{trials} trials × {seeds} seed{'s' if seeds > 1 else ''} = {trials * seeds} runs, "
                               f"{len(objectives())} objective{'s' if len(objectives()) > 1 else ''}, "
                               f"{offsets} offset{'s' if offsets != 1 else ''}, {len(chosen_parameters())} model parameter"
                               f"{'s' if len(chosen_parameters()) != 1 else ''}.", class_="mb-1"), outputs, use, few)

    @ui.bind_task_button(button_id="cal_run")
    @reactive.extended_task
    async def calibration_task(folder, parallel):
        return await asyncio.to_thread(run_calibration, folder, state, parallel)

    def running():
        return calibration_task.status() == "running"

    def start(folder, parallel=None):
        last.set(None)
        running_folder.set(str(folder))
        to_select.set(str(folder))
        changed.set(changed() + 1)
        calibration_task.invoke(str(folder), parallel or input.cal_parallel())

    @reactive.effect
    @reactive.event(input.cal_run)
    def start_calibration():
        if busy():
            ui.notification_show("A run or analysis is in progress: wait for it, or cancel it, before a calibration.", type="warning")
            return
        folder = make_calibration()
        if folder is not None:
            start(folder)
            temperature = read_calibration(folder).get("temperature") or {}
            ui.notification_show(f"Running {Path(folder).name}. {record_windows(folder)}"
                                 + (f" {trend_said(temperature)}." if temperature.get("trend") else "")
                                 + f" {limits_said(read_calibration(folder)['objectives'])}"
                                 + (f" {observation_said(read_calibration(folder).get('observation'))}."
                                    if read_calibration(folder).get("observation") else ""), type="message", duration=15)

    @reactive.effect
    @reactive.event(input.cal_create)
    def create_only():
        folder = make_calibration()
        if folder is None:
            return
        to_select.set(str(folder))
        changed.set(changed() + 1)
        threads_ = read_calibration(folder)["setup"]["run"]["threads"]
        ui.notification_show(f"Created {Path(folder).name}, not run. It is chosen under Calibrations: press Resume here to run it on "
                             f"this computer, Send it to LEONARDO in Run on LEONARDO (CINECA), or run `mobile calibrate {folder}` ({threads_} "
                             f"thread{'s' if threads_ > 1 else ''} per run). {record_windows(folder)} "
                             f"{limits_said(read_calibration(folder)['objectives'])}"
                             + (f" {observation_said(read_calibration(folder).get('observation'))}."
                                if read_calibration(folder).get("observation") else ""), type="message", duration=15)

    def make_calibration():
        """The folder of a new calibration as the card says, or None after saying what is wrong."""
        found = problems()
        nagent, seed = agents(), input.seed()
        if not all(isinstance(value, int) and value >= 1 for value in (nagent, seed)):
            found.append("HA must be positive and the seed a positive whole number.")
        elif ha() < 1:
            found.append(HA_BELOW_ONE)
        name = input.cal_name().strip()
        if run_name_problem(name, calibrations_dir(setup().runs_dir)):
            found.append(run_name_problem(name, calibrations_dir(setup().runs_dir)))
        if found:
            ui.notification_show(" ".join(found), type="error")
            return
        output = tuple(selected_output())  # Only the outputs applied, which include those the objectives need (problems)
        temperature = {"cells": [{"lat": u["lat"], "lon": u["lon"], **({"members": u["members"]} if "members" in u else {})}
                                 for u in chosen_cells()],
                       "first": (input.cal_dt_low(), input.cal_dt_high()), "gap": gap_range(),
                       "ordered": bool(keep_order()),
                       **({"size": input.cal_region_size()} if input.cal_regions() == "boxes" else {}),
                       **({"trend": (input.cal_trend_low(), input.cal_trend_high())} if input.cal_trend() else {})} if input.cal_offsets() else None
        parameters = chosen_parameters()
        calibrated = {parameter.name for parameter in parameters}
        fixed = {key: value for key, value in {**setup().params, **overrides()}.items() if key not in calibrated}
        try:
            config = replace(setup(), params=fixed, output=output).with_run(nagent=nagent, seed=seed,
                                                                                                       threads=threads())
            folder = create_calibration(config, [{k: v for k, v in o.items() if k not in ("output", "describe")} for o in objectives()],
                                        views=[{k: v for k, v in o.items() if k not in ("output", "describe")} for o in views()],
                                        parameters=parameters, temperature=temperature, seeds=[seed + i for i in range(input.cal_seeds())],
                                        n_trials=input.cal_trials(), sampler=input.cal_sampler(), startup_trials=input.cal_startup(),
                                        sampler_seed=seed, name=name or None, validation=validation(), observation=observation())
        except (ConfigError, CalibrationError, DataError, ValueError, OSError) as error:
            ui.notification_show(f"The calibration cannot be made: {error}", type="error")
            return None
        ui.update_text("cal_name", value="")
        return folder

    @reactive.effect
    @reactive.event(input.cal_resume)
    def resume_calibration():
        folder = input.cal_previous()
        if not folder:
            return
        if running() or busy():
            ui.notification_show("Wait for the run, analysis or calibration in progress, or cancel it, before resuming.", type="warning")
            return
        record = read_calibration(folder)
        if not resumable(record):
            ui.notification_show(OLD_CALIBRATION, type="error")
            return
        if record["status"] == "finished":
            ui.notification_show("This calibration has finished: all its trials are done.", type="message")
            return
        if is_running(folder):
            ui.notification_show(f"This calibration is running already ({running_where(folder)}): wait for it, or stop it there.",
                                 type="warning")
            return
        # Its runs keep the threads it was made with: as many at a time as fit in the cores with them
        threads_, cores = record["setup"]["run"]["threads"], os.cpu_count() or 1
        parallel = input.cal_parallel() if isinstance(input.cal_parallel(), int) and input.cal_parallel() >= 1 else 1
        if parallel * threads_ > cores:
            parallel = max(1, cores // threads_)
            ui.notification_show(f"Resumed {parallel} at a time: its runs use {threads_} threads each, and this computer has {cores} cores.",
                                 type="message", duration=8)
        start(folder, parallel)

    @reactive.effect
    @reactive.event(input.cal_template)
    def use_as_template():
        """Fill the card and the objectives from the calibration chosen, for a new one; say what could not be filled."""
        folder = input.cal_previous()
        if not folder:
            ui.notification_show("Choose a calibration under Calibrations first.", type="warning")
            return
        try:
            record = read_calibration(folder)
        except (OSError, ValueError) as error:
            ui.notification_show(f"It cannot be read: {error}", type="error")
            return
        name, notes = Path(folder).name, []
        # The objectives whose observations are still where they were
        taken, missing = [], []
        for objective in resolved(folder, record)["objectives"]:
            files = [objective[key] for key in ("data", "data_raw") if objective.get(key)]
            if not all(Path(path).is_file() for path in files):
                missing.append(objective["name"])
                continue
            taken.append({**objective,
                          "describe": f"{objective['metric'].replace('_', ' ')} of {objective['variable']}, "
                                      f"{len(objective.get('steps') or [])} model steps"
                                      + (f", limit {limit_text(objective)}" if objective.get("limit") is not None else "")
                                      + f": from the template {name}"})
        objectives.set(taken)
        pinned = []  # Its views, the same way
        for view in resolved(folder, record)["views"]:
            if not all(Path(view[key]).is_file() for key in ("data", "data_raw") if view.get(key)):
                missing.append(f"{view['name']} (view)")
                continue
            pinned.append({**view, "describe": f"view of {view['variable']}, {len(view.get('steps') or [])} model steps: from the "
                                               f"template {name}"})
        views.set(pinned)
        # The outputs: those its objectives and views need, the others off, to be applied in tab 2
        needed, _ = needed_outputs([*taken, *pinned])
        needed.update(observation_outputs(record.get("observation")))
        for group in OUTPUT_FLAGS.values():
            for flag, _, _ in group:
                ui.update_switch(output_switch_id(flag), value=flag in needed)
        if missing:
            notes.append(f"objectives or views left out, their observations are no longer where they were: {', '.join(missing)}")
        # Validation windows: the first in the box shown, any others added under it
        window = record.get("validation")
        restored = validation_windows(window)
        ui.update_switch("cal_validation", value=bool(restored))
        if restored:
            ui.update_date_range("cal_validation_dates", start=restored[0][0], end=restored[0][1])
        extra_windows.set([(next(window_ids), (pd.Timestamp(first).date(), pd.Timestamp(last).date())) for first, last in restored[1:]])
        # The observational model
        observed = record.get("observation")
        ui.update_switch("cal_observation", value=bool(observed))
        if observed:
            ui.update_numeric("cal_obs_rho_low", value=observed["rho"][0])
            ui.update_numeric("cal_obs_rho_high", value=observed["rho"][1])
            ui.update_numeric("cal_obs_k_low", value=observed["k"][0])
            ui.update_numeric("cal_obs_k_high", value=observed["k"][1])
            ui.update_numeric("cal_obs_draws", value=observed["draws"])
        # Optuna and runs; the seed of tab 1 is the first seed
        ui.update_select("cal_sampler", selected=record["sampler"]["name"])
        ui.update_numeric("cal_trials", value=record["n_trials"])
        ui.update_numeric("cal_startup", value=record["sampler"]["startup_trials"])
        ui.update_numeric("cal_seeds", value=len(record["seeds"]))
        ui.update_numeric("cal_threads", value=record["setup"]["run"]["threads"])
        ui.update_numeric("seed", value=record["seeds"][0])
        ui.update_text("cal_name", value=unique_name(name, set(list_names())))
        # Model parameters
        sliders = slider_setup()["sliders"]
        calibrated = {parameter["name"]: parameter for parameter in record.get("parameters", [])}
        for slider in sliders:
            ui.update_checkbox(f"cal_use_{slider}", value=slider in calibrated)
        for parameter in calibrated.values():
            if parameter["name"] not in sliders:
                notes.append(f"{parameter['name']} is not a slider of this model: left out")
                continue
            ui.update_select(f"cal_dist_{parameter['name']}", selected=parameter["distribution"])
            ui.update_numeric(f"cal_low_{parameter['name']}", value=parameter["low"])
            ui.update_numeric(f"cal_high_{parameter['name']}", value=parameter["high"])
        # Temperature offsets: on the cells or regions of the setup now
        temperature = record.get("temperature")
        ui.update_switch("cal_offsets", value=bool(temperature))
        trend = (temperature or {}).get("trend")
        ui.update_switch("cal_trend", value=bool(trend))
        if trend:
            ui.update_numeric("cal_trend_low", value=trend[0])
            ui.update_numeric("cal_trend_high", value=trend[1])
        if temperature:
            ui.update_numeric("cal_dt_low", value=temperature["first"][0])
            ui.update_numeric("cal_dt_high", value=temperature["first"][1])
            here = cells()
            matched = None if isinstance(here, str) else template_regions(temperature["cells"], here, temperature.get("size"))
            if matched is None:
                notes.append("its offset cells or regions are not those of the setup now: tick them by hand")
            else:
                size, ticks = matched
                mode = "boxes" if size else "cells"
                redrawn = input.cal_regions() != mode or (size and input.cal_region_size() != size)
                ui.update_radio_buttons("cal_regions", selected=mode)
                if size:
                    ui.update_numeric("cal_region_size", value=size)
                pending = {"gap": tuple(temperature["gap"]), "ordered": bool(temperature.get("ordered", True))}
                if redrawn:
                    pending["ticks"] = ticks  # Taken by the table when it is drawn again
                else:
                    found = units()
                    for i, unit in enumerate(found if not isinstance(found, str) else []):
                        ui.update_checkbox(f"cal_cell_{i}", value=(round(unit["lat"], 6), round(unit["lon"], 6)) in ticks)
                    if "cal_gap_low" in input:
                        ui.update_numeric("cal_gap_low", value=temperature["gap"][0])
                        ui.update_numeric("cal_gap_high", value=temperature["gap"][1])
                    if "cal_keep_order" in input:
                        ui.update_switch("cal_keep_order", value=bool(temperature.get("ordered", True)))
                template_pending.set(pending)
        # Its setup in tab 1, its fixed parameters on the sliders, HA for its agents
        notes += load_template(record)
        said = windows_said(taken, period_of(setup().period), window)
        ui.notification_show(ui.TagList(f"Filled from {name} for a new calibration (named {unique_name(name, set(list_names()))}): "
                                        "change what you like, then Create only or Run calibration.",
                                        windows_tags(said, empty="") if said else None,
                                        ui.p(f"{trend_said(temperature)}.", class_="small mb-0") if trend else None,
                                        ui.tags.ul(*[ui.tags.li(note) for note in notes], class_="mb-0") if notes else None),
                             type="warning" if notes or any(w or p for *_, w, p in said) else "message",
                             duration=None if notes else 15)

    def list_names():
        root = calibrations_dir(setup().runs_dir)
        return [path.name for path in root.iterdir()] if root.is_dir() else []

    @reactive.effect
    def enable_buttons():
        ui.update_action_button("cal_cancel", disabled=not running())
        ui.update_action_button("cal_resume", disabled=running())

    @reactive.effect
    @reactive.event(input.cal_cancel)
    def cancel_calibration():
        state.cancel()

    @reactive.effect
    def collect():
        status = calibration_task.status()
        if status in ("success", "error"):
            with reactive.isolate():
                last.set(calibration_task.result() if status == "success" else "error")
                changed.set(changed() + 1)

    @render.ui
    def cal_run_status():
        if running():
            reactive.invalidate_later(1)
            done, total, failed, active, elapsed, left, message = state.snapshot()
            if message == "Starting":
                return ui.card(ui.p("Starting the calibration…", class_="mb-0"), class_="mt-3")
            text = f"Trials: {done:,} of {total:,} done, {active} runs going now" + (f", {failed:,} failed" if failed else "")
            text += f". Elapsed {_clock(elapsed)}" + (f", about {_clock(left)} left." if left is not None else ".")
            if state.cancelled:
                text = "Cancelling: stopping the runs in progress…"
            bar = ui.div(class_="progress-bar", style=f"width: {100 * done / max(total, 1):.1f}%;")
            return ui.card(ui.p(text, class_="mb-1"), ui.div(bar, class_="progress"), class_="mt-3")
        record = last()
        if record is None:
            return None
        if record == "error":
            return ui.card(ui.p("The calibration stopped with an error. The terminal you started the GUI from shows why."),
                           class_="border-danger mt-3")
        trials = f"{record['completed']:,} of {record['n_trials']:,} trials completed" + (f", {record['failed']} failed" if record["failed"] else "")
        if record["status"] == "finished":
            return ui.p(f"Calibration finished: {trials}.", class_="mt-3 mb-0")
        if record["status"] == "stopped":
            return ui.card(ui.p(f"Calibration stopped: {trials}. Too many trials failed to go on (the first ones all, or more than "
                                "one in ten), the disk or the quota is full, or an error stopped it. The end of the log of a run, or the "
                                "error:", class_="mb-1"),
                           ui.tags.pre(record.get("failure") or "", class_="small mb-1"),
                           ui.p("Fix the cause and press Resume.", class_="mb-0"), class_="border-danger mt-3")
        return ui.p(f"Calibration {record['status']}: {trials}. Choose it under Calibrations and press Resume to go on.", class_="mt-3 mb-0")

    @reactive.effect
    def refresh_calibrations():
        changed()
        found = list_calibrations(setup().runs_dir)
        if any(record.get("status") == "running" and is_running(folder) for folder, record in found.items()):
            reactive.invalidate_later(ELSEWHERE_SECONDS)  # Run by another process, e.g. a batch job: its label changes
        with reactive.isolate():
            selected = to_select() or (input.cal_previous() if input.cal_previous() in found else next(iter(found), None))
            to_select.set(None)
        ui.update_select("cal_previous", choices={folder: calibration_label(folder, record) for folder, record in found.items()},
                         selected=selected)

    def shown():
        """The calibration shown below: the one running, else the one chosen."""
        return running_folder() if running() else input.cal_previous() or None

    @render.ui
    def cal_previous_info():
        changed()  # Drawn again when a calibration starts or ends, and while one runs, as its status changes
        if running():
            reactive.invalidate_later(REFRESH_SECONDS)
        folder = input.cal_previous()
        if not folder:
            return ui.p(f"None yet in {calibrations_dir(setup().runs_dir)}", class_="small text-muted")
        try:
            record = read_calibration(folder)
        except (OSError, ValueError):
            return None
        lines = [f"{o['name']}: {o['metric'].replace('_', ' ')} of {o['variable']}"
                 + (f", limit: {limit_text(o)} (beyond it a trial is kept off the front)" if o.get("limit") is not None else "")
                 for o in record["objectives"]]
        temperature = record.get("temperature")
        if temperature:
            lines.append(f"Temperature offsets of {len(temperature['cells'])} cells or regions: dT₁ in {temperature['first']} °C, gaps in "
                         f"{temperature['gap']} °C; means {', '.join(f'{m:.2f}' for m in temperature['means'])} °C")
            if temperature.get("trend"):
                lines.append(trend_said(temperature))
        lines += [f"{view['name']}: view of {view['variable']}, drawn for each trial, not optimised" for view in record.get("views") or []]
        if record.get("observation"):
            lines.append(observation_said(record["observation"]))
        for parameter in record.get("parameters", []):
            lines.append(f"{parameter['name']}: {parameter['distribution']} from {parameter['low']:.4g} to {parameter['high']:.4g}")
        said = record_windows(folder)
        held = validation_windows(record.get("validation"))
        if said:
            lines.append(said + (" The validation window is left out of the calibration; each trial is scored on it too."
                                 if len(held) == 1 else " The validation windows are left out of the calibration; each trial "
                                 "is scored on each of them too." if held else ""))
        elif held:
            lines.append(f"Validation window{'s' if len(held) > 1 else ''} "
                         f"{', '.join(f'{first} to {last}' for first, last in held)}: left out of the calibration, each trial "
                         f"scored on {'it' if len(held) == 1 else 'each'} too")
        status = status_of(folder, record)
        if status == "running" and not (running() and running_folder() == folder):
            reactive.invalidate_later(REFRESH_SECONDS)  # Run by another process: drawn again as it goes on
        lines.insert(0, f"Status: {status}"
                     + (" (no process runs it any more, e.g. the GUI was closed or the job ended: Resume goes on with it)"
                        if status == "interrupted" else f" by another process: {running_where(folder)}"
                        if status == "running" and not (running() and running_folder() == folder) else ""))
        lines.append(f"Sampler {record['sampler']['name']}, {record['n_trials']} trials, seeds {record['seeds']}, "
                     f"{record['setup']['run']['threads']} thread{'s' if record['setup']['run']['threads'] > 1 else ''} per run")
        return ui.div(ui.tags.ul(*[ui.tags.li(line) for line in lines], class_="mb-1"), ui.p(f"Folder: {folder}", class_="mb-0"),
                      class_="small text-muted")

    last_read = {}  # folder -> (record, rows, front): the last that could be read, kept while a read fails

    @reactive.calc
    def progress():
        """(record, rows, front) of the calibration shown, read again every few seconds while it runs. While it cannot be
        read (e.g. a trial or a Refresh writing its study), the last read, not nothing: the plots do not blank out."""
        folder = shown()
        if running() or (folder and is_running(folder)):  # Here, or by another process, e.g. a batch job
            reactive.invalidate_later(REFRESH_SECONDS)
        changed()
        if not folder:
            return None
        try:
            found = read_calibration(folder), trials_table(folder), best_trials(folder)
        except (OSError, ValueError, KeyError, RuntimeError, SQLAlchemyError):
            return last_read.get(folder)  # Not readable now, e.g. while the first trial is written
        last_read[folder] = found
        return found

    sent = {}  # plot -> what was drawn in it last: a figure is sent again only when what it shows changes

    async def send_new(plot, key, figure):
        """Send a figure (or a function making it) unless the plot already shows it (the same key): redrawing the same
        figure at each refresh would undo a zoom, and could put back an older figure after a newer one."""
        if sent.get(plot) == key:
            return
        sent[plot] = key
        await send_figure(session, plot, figure() if callable(figure) else figure)

    # The menus of the calibration shown, set only when their choices change: drawn again at each refresh, a menu would
    # put back the choice it was drawn with, undoing one made in the meantime
    menu_frame = reactive.value(None)  # (folder, objective choices, objective and view choices), or None without a front
    trial_menu = reactive.value({})  # {number: label} of the trials of the front

    @reactive.effect
    def update_menus():
        found = progress()
        frame, trials = None, {}
        if found is not None and found[2]:
            record, _, front = found
            frame = (shown(), {str(k): o["name"] for k, o in enumerate(record["objectives"])}, comparison_choices(record))
            trials = {str(row["number"]): f"Trial {row['number']}" for row in sorted(front, key=lambda row: row["number"])}
        with reactive.isolate():
            if frame != menu_frame():
                menu_frame.set(frame)
            if trials != trial_menu():
                trial_menu.set(trials)

    @reactive.effect
    def update_trial_choices():
        trials = trial_menu()
        if not trials or "cal_best_trial" not in input:
            return
        with reactive.isolate():
            current = input.cal_best_trial()
        ui.update_select("cal_best_trial", choices=trials, selected=current if current in trials else next(iter(trials)))

    log_options = reactive.value(())  # ((index, name, whether all its values are above 0), …) of the calibration shown

    @reactive.effect
    def update_log_options():
        found = progress()
        options = ()
        if found is not None:
            record, rows, _ = found
            done = [row for row in rows if row["state"] == "COMPLETE"]
            options = tuple((k, o["name"], bool(done) and all(row["values"][k] is not None and row["values"][k] > 0 for row in done))
                            for k, o in enumerate(record["objectives"]))
        with reactive.isolate():
            if options != log_options():
                log_options.set(options)

    @render.ui
    def cal_log_choice():
        options = log_options()
        if not options:
            return None
        able = {str(k): name for k, name, positive in options if positive}
        unable = [name for _, name, positive in options if not positive]
        with reactive.isolate():
            selected = [k for k in (input.cal_log() if "cal_log" in input else []) if k in able]
        return ui.div(
            ui.input_checkbox_group("cal_log", with_tip("Log scale", "The values of an objective on a log scale, in its panel "
                                    "above: for those whose values span orders of magnitude. Only objectives whose values are "
                                    "all above 0."), able, selected=selected, inline=True) if able else None,
            ui.p(f"Not on a log scale, with values of 0 or below: {', '.join(unable)}.", class_="small text-muted mb-0")
            if unable else None,
            class_="small")

    def logged():
        """The indices of the objectives drawn on a log scale: ticked, and with all their values above 0."""
        able = {k for k, _, positive in log_options() if positive}
        return tuple(sorted(int(k) for k in (input.cal_log() if "cal_log" in input else []) if int(k) in able))

    @reactive.effect
    async def draw_history():
        found = progress()
        if found is None or not any(row["state"] == "COMPLETE" for row in found[1]):
            text = "The objectives of each trial are drawn here once trials are done."
            await send_new("cal_history_plot", ("message", text), lambda: message_figure(text))
            return
        record, rows, _ = found
        log = logged()
        await send_new("cal_history_plot", (shown(), tuple((row["number"], row["state"]) for row in rows), log),
                       lambda: calibration_history_figure(rows, record["objectives"], log))

    front_drawn = reactive.value(None)  # front_key of what the Pareto table shows

    @reactive.effect
    def front_changed():
        """The table is sent again only when what it shows changes: sent at each refresh of the progress, it would scroll
        back to its left and top every few seconds."""
        key = (shown(), front_key(progress()))
        with reactive.isolate():
            if key != front_drawn():
                front_drawn.set(key)

    @render.ui
    def cal_front():
        front_drawn()
        with reactive.isolate():
            found = progress()
        if found is None:
            return ui.p("Choose a calibration under Calibrations to see its Pareto front.", class_="small text-muted mb-0")
        record, every, front = found
        if not front:
            completed = infeasible_counts(record, every)[0]
            if not completed:
                return ui.p("No Pareto front yet: no trial is done.", class_="small text-muted mb-0")
            return ui.div(ui.p(f"No Pareto front yet: all {completed} completed trials are infeasible.", class_="small text-muted mb-1"),
                          *[ui.p(note, class_="small text-muted mb-1") for note in infeasible_notes(record, every)])
        names = [o["name"] for o in record["objectives"]]
        means = (record.get("temperature") or {}).get("means") or []
        trended = bool((record.get("temperature") or {}).get("trend"))
        parameters = [parameter["name"] for parameter in record.get("parameters", [])]
        held = window_columns(record)
        observed_columns = OBSERVED_COLUMNS if record.get("observation") else ()
        covered = coverage_parts(record)
        distances = ideal_distances(front, record["objectives"])
        columns = front_columns(record)
        key, descending = front_sort()
        if key not in columns:
            key, descending = IDEAL, False
        ordered = sort_rows(front, key, descending, distances, record)
        everything = "cal_front_all" in input and input.cal_front_all()
        shown_rows = ordered if everything else ordered[:FRONT_FIRST]

        def head(column, text, **attributes):
            arrow = (" ▼" if descending else " ▲") if column == key else ""
            click = f"Shiny.setInputValue('cal_front_sort_click', '{column}', {{priority: 'event'}})"
            return ui.tags.th(text, ui.tags.span(arrow, class_="text-primary"), role="button", tabindex="0",
                              title="Sort by this column; click again for the other way (▼ high to low, ▲ low to high)",
                              onclick=click, onkeydown=f"if (event.key === 'Enter' || event.key === ' ') {{ event.preventDefault(); {click}; }}",
                              style="cursor: pointer; white-space: nowrap;", **attributes)

        header = ui.tags.tr(head("number", "Trial"), head(IDEAL, "Distance to the ideal"),
                            *[head(f"o{k}", name) for k, name in enumerate(names)],
                            *[head(column, f"{name} ({label})", class_="text-secondary")
                              for keys, label in held for column, name in zip(keys, names)],
                            *[head(f"t{k}", f"dT{k + 1} → mean") for k in range(len(means))],
                            *([head(TREND, "Trend [°C/decade]")] if trended else []),
                            *[head(f"p:{name}", name) for name in parameters],
                            *[head(key, label) for key, label in observed_columns],
                            *[head(f"c:{part}:{k}", f"{name} coverage{f' ({label})' if label else ''}", class_="text-secondary")
                              for part, label in covered for k, name in enumerate(names)])
        rows = [ui.tags.tr(ui.tags.td(str(row["number"])), ui.tags.td(f"{distances[row['number']]:.3f}"),
                           *[ui.tags.td(f"{value:.4g}") for value in row["values"]],
                           *[ui.tags.td("–" if value is None else f"{value:.4g}", class_="text-secondary")
                             for scores in window_scores(record, row) for value in (scores or [None] * len(names))],
                           *[ui.tags.td(f"{row['offsets'][f'dT_{k + 1}']:+.2f} → {means[k] + row['offsets'][f'dT_{k + 1}']:.2f} °C")
                             for k in range(len(means))],
                           *([ui.tags.td("–" if row["offsets"].get("dT_trend") is None else f"{row['offsets']['dT_trend']:+.2f}")]
                             if trended else []),
                           *[ui.tags.td(f"{row['params'][name]:.4g}") for name in parameters],
                           *[ui.tags.td("–" if row["params"].get(key[2:]) is None else f"{row['params'][key[2:]]:.3g}")
                             for key, _ in observed_columns],
                           *[ui.tags.td("–" if coverage_of(row, part, k) is None else f"{100 * coverage_of(row, part, k):.0f} %",
                                        class_="text-secondary")
                             for part, _ in covered for k in range(len(names))])
                for row in shown_rows]
        return ui.div(ui.p("Click a column title to sort by it, again for the other way."
                           + (" Coverage: the share of the data within the band of the middle 95 % of the trial's reported "
                              "series (about 95 % for a model consistent with the data)." if covered else ""),
                           class_="small text-muted mb-1"),
                      ui.tags.div(ui.tags.table(ui.tags.thead(header), ui.tags.tbody(*rows), class_="table table-sm small mb-1"),
                                  style="overflow-x: auto;"),
                      ui.p(f"The first {len(shown_rows)} of the {len(front)} trials of the front, in this order: Show all for the "
                           "others." if len(shown_rows) < len(front) else f"All {len(front)} trials of the front.",
                           class_="small text-muted mb-1"),
                      *[ui.p(note, class_="small text-muted mb-1") for note in infeasible_notes(record, every)])

    front_sort = reactive.value((IDEAL, False))  # (column, high to low) of the Pareto front: closest to the ideal first

    @reactive.effect
    @reactive.event(input.cal_front_sort_click)
    def sort_by_column():
        """A click on a column title: sort by it, best first for an objective; again on the same: the other way."""
        column = input.cal_front_sort_click()
        key, descending = front_sort()
        if column == key:
            front_sort.set((key, not descending))
            return
        found = progress()
        objectives_ = found[0]["objectives"] if found is not None else []
        index = column[1:] if column[:1] in ("o", "v") else ""
        best_high = index.isdigit() and int(index) < len(objectives_) and objectives_[int(index)]["direction"] == "maximize"
        front_sort.set((column, best_high))

    @render.ui
    def cal_front_options():
        if menu_frame() is None:
            return None
        with reactive.isolate():
            everything = bool(input.cal_front_all()) if "cal_front_all" in input else False
        return ui.input_switch("cal_front_all", f"Show all (else the first {FRONT_FIRST})", value=everything)

    @render.ui
    def cal_best_choice():
        frame = menu_frame()
        if frame is None:
            return None
        objectives_ = frame[2]
        with reactive.isolate():
            trials = trial_menu()
            trial = input.cal_best_trial() if "cal_best_trial" in input and input.cal_best_trial() in trials else next(iter(trials))
            objective = input.cal_best_objective() if "cal_best_objective" in input and input.cal_best_objective() in objectives_ else "0"
        return ui.layout_columns(ui.input_select("cal_best_trial", "Trial of the Pareto front", trials, selected=trial),
                                 ui.input_select("cal_best_objective", "Against the data of", objectives_, selected=objective),
                                 col_widths=(6, 6), fill=False)

    comparisons = {}  # (folder, trial, objective, drivers) -> (figure, problem with the drivers)

    @reactive.effect
    async def draw_best():
        found = progress()
        folder = shown()
        if found is None or not found[2] or "cal_best_trial" not in input or not input.cal_best_trial():
            text = "A trial of the Pareto front, against the data, is drawn here."
            await send_new("cal_best_plot", ("message", text), lambda: message_figure(text))
            return
        number, choice = int(input.cal_best_trial()), input.cal_best_objective() or "0"
        if str(number) not in trial_menu() or choice not in comparison_choices(found[0]):
            return  # A choice of another calibration, until its menus follow
        kind, index = comparison_choice(choice)
        chosen = driver_choices(input, "cal_best_driver")
        figure, problem = trial_figure(folder, found[0], number, index, chosen, kind)
        best_problem.set(problem)
        key = (folder, number, kind, index, tuple(sorted(chosen.items())))
        if isinstance(figure, str):
            await send_new("cal_best_plot", key, lambda: message_figure(figure))
            return
        row = next((row for row in found[2] if row["number"] == number), {})
        with_compared(figure, f"Trial {number}, against {comparison_name(found[0], kind, index)} "
                              f"{reporting_said(found[0], row, index if kind == OBJECTIVE else None)}"
                              f"{validation_scores(found[0], row)}")
        await send_new("cal_best_plot", key, figure)

    best_problem = reactive.value(None)

    @render.ui
    def cal_best_problem():
        return ui.p(best_problem(), class_="small text-danger mb-1") if best_problem() else None

    def trial_figure(folder, record, number, index, chosen, kind=OBJECTIVE):
        """(a figure of trial `number` against the data of objective `index` (or view, kind VIEW), with the drivers chosen of its run below, and
        what is wrong with any of the drivers), or (a str saying why there is no figure, None). The figures are kept: a
        trial does not change once done; each is given as a copy, for its own title."""
        key = (folder, number, kind, index, tuple(sorted(chosen.items())))
        if key not in comparisons:
            window = record.get("validation")
            try:
                part = None
                model, data, m, d, labels = trial_comparison(folder, number, index, kind=kind)
                if window and data.shape != "dated":  # E.g. a climatology: that of the calibration years, as scored
                    part = "calibration"
                    model, data, m, d, labels = trial_comparison(folder, number, index, part, kind=kind)
                reported = model_band(trial_band(folder, number, index, part, kind), model)
            except (DataError, OSError, KeyError, ValueError) as error:
                return f"Trial {number} cannot be drawn: {error}.", None
            # The drivers of the run of the trial (its first seed), within the periods the model and the data share
            run_dir = trial_folder(folder, number) / f"seed_{record['seeds'][0]}"
            first, last = paired_span(data, labels)
            drivers, problems = [], []
            for name, (period, how, by_month) in chosen.items():
                try:
                    with NETCDF_LOCK:
                        drivers.append((name, DRIVERS[name][0], driver_panel(run_dir, name, period, how, by_month, first, last)))
                except (DataError, OSError, KeyError) as error:
                    problems.append(f"{DRIVERS[name][0]}: {error}")
            figure = comparison_figure(model, data, labels, m, d, scale=True, drivers=drivers, reported=reported)
            if window and data.shape == "dated":
                mark_windows(figure, (str(data.index["start"].min().date()), str(data.index["end"].max().date())), window)
            elif window:
                figure.add_annotation(x=0, y=1, xref="paper", yref="paper", text="calibration window only", showarrow=False,
                                      xanchor="left", yanchor="bottom", font={"size": 11, "color": "#64748b"})
            # The values each part really compared (a filter's cut ends are not), for the title: see with_compared
            parts = []
            for name, label in compared_parts(window):
                try:
                    parts.append((label, trial_comparison(folder, number, index, name, kind=kind)[4]))
                except (DataError, OSError, KeyError, ValueError):
                    parts.append((label, []))
            unit = COMPARED_UNITS.get(period_kind(data), "values") if data.shape == "dated" else "values"
            figure.update_layout(meta={**(figure.layout.meta or {}), "compared": compared_said(parts, unit)})
            comparisons[key] = (figure, "; ".join(problems) or None)
        figure, problem = comparisons[key]
        return go.Figure(figure), problem

    def with_compared(figure, title):
        """Title a trial's figure, with a second line saying what each part compared (trial_figure), if it has one."""
        compared = (figure.layout.meta or {}).get("compared")
        if not compared:
            figure.update_layout(title=title)
            return
        margin = figure.layout.margin.to_plotly_json()
        figure.update_layout(title=f"{title}<br><span style='font-size: 0.85em'>{compared}</span>",
                             margin={**margin, "t": (margin.get("t") or 44) + 18})

    def reporting_said(record, row, index=None):
        """How the model of a trial is drawn, for a title: scaled to the mean of the data, or, with the observational model,
        the median of its reported series with its ρ̄ and k, and the coverage of objective `index` (None for a view)."""
        if not record.get("observation"):
            return "(model scaled to the mean of the data)"
        reporting = row.get("reporting") or {}
        said = ", ".join(f"{name} {reporting[key]:.3g}" for key, name in (("rho", "ρ̄"), ("k", "k")) if reporting.get(key) is not None)
        covered = [f"{label + ' ' if label else ''}{100 * coverage_of(row, part, index):.0f} %"
                   for part, label in coverage_parts(record) if index is not None and coverage_of(row, part, index) is not None]
        if covered:
            said += ("; " if said else "") + "coverage " + ", ".join(covered)
        return f"(model: median of its reported series{'; ' + said if said else ''})"

    def validation_scores(record, row):
        """'; validation: name value, ...' of a trial, for a title, if the calibration has validation windows (one part
        per window, 'validation 1: …', in date order, when there are several)."""
        said = [f"; {label}: " + ", ".join(f"{o['name']} {'–' if value is None else f'{value:.3g}'}"
                                           for o, value in zip(record["objectives"], scores))
                for (_, label), scores in zip(window_columns(record), window_scores(record, row)) if scores]
        return "".join(said)

    start_problem = reactive.value(None)

    @render.ui
    def cal_start_problem():
        return ui.p(start_problem(), class_="small text-danger mb-1") if start_problem() else None

    @reactive.effect
    async def draw_start():
        """Where the calibration started: its trial with no offset (or, without one, its first trial), against the same data
        as the trial above, to see how far the calibration has come."""
        found = progress()
        folder = shown()
        if found is None or not found[2] or "cal_best_objective" not in input:
            text = "Where the calibration started, against the data, is drawn here."
            await send_new("cal_start_plot", ("message", text), lambda: message_figure(text))
            return
        record, rows, _ = found
        start = next((row for row in rows if row["baseline"] and row["state"] == "COMPLETE"), None)
        first = next((row for row in rows if row["number"] == 0 and row["state"] == "COMPLETE"), None)
        row = start or first
        if row is None:
            text = "Where the calibration started is drawn here once its first trial is done."
            await send_new("cal_start_plot", ("message", text), lambda: message_figure(text))
            return
        choice = input.cal_best_objective() or "0"
        if choice not in comparison_choices(record):
            return  # A choice of another calibration, until its menus follow
        kind, index = comparison_choice(choice)
        chosen = driver_choices(input, "cal_start_driver")
        figure, problem = trial_figure(folder, record, row["number"], index, chosen, kind)
        start_problem.set(problem)
        key = (folder, row["number"], kind, index, tuple(sorted(chosen.items())))
        if isinstance(figure, str):
            await send_new("cal_start_plot", key, lambda: message_figure(figure))
            return
        what = "no temperature offset" if start else "the first trial (none without offsets)"
        values = ", ".join(f"{o['name']} {value:.3g}" for o, value in zip(record["objectives"], row["values"]))
        with_compared(figure, f"Start: trial {row['number']}, {what} ({values}), against {comparison_name(record, kind, index)}"
                              + (f" {reporting_said(record, row, index if kind == OBJECTIVE else None)}"
                                 if record.get("observation") else "")
                              + f"{validation_scores(record, row)}")
        await send_new("cal_start_plot", key, figure)

    @render.ui
    def cal_figure_objective():
        frame = menu_frame()
        if frame is None or not FIGURES[input.cal_figure()][3]:
            return None
        choices = frame[1]
        with reactive.isolate():
            selected = input.cal_figure_index() if "cal_figure_index" in input and input.cal_figure_index() in choices else "0"
        return ui.input_select("cal_figure_index", "Of the objective", choices, selected=selected)

    @render.ui
    def cal_figure_help():
        text, link = figure_help(input.cal_figure())
        names = ""
        found = progress()
        if found is not None and found[0].get("temperature") and input.cal_figure() not in ("distributions", "timeline"):
            names = (" Optuna's figures show what it samples: dT_1 and the gaps (gap_2, …)"
                     + (" and the trend (dT_trend)" if found[0]["temperature"].get("trend") else "") + ", from which the offsets of the cells "
                     "follow (the equation above).")
        return ui.p(text + names, " ", ui.a("Optuna documentation", href=link, target="_blank") if link else None,
                    class_="small text-muted mb-1")

    results = {}  # (folder, trials done, figure, objective) -> figure

    @reactive.effect
    async def draw_results():
        found = progress()
        folder = shown()
        kind = input.cal_figure()
        index = int(input.cal_figure_index()) if FIGURES[kind][3] and "cal_figure_index" in input and input.cal_figure_index() else 0
        if found is None:
            text = "Choose a calibration under Calibrations to see its results."
            await send_new("cal_results_plot", ("message", text), lambda: message_figure(text))
            return
        done = sum(row["state"] == "COMPLETE" for row in found[1])
        key = (folder, done, kind, index)
        if key not in results:
            try:
                results[key] = results_figure(folder, kind, index)
            except ResultsError as error:
                await send_new("cal_results_plot", key, lambda: message_figure(f"Not yet: {error}."))
                return
            except (ValueError, RuntimeError, KeyError, ZeroDivisionError) as error:  # From Optuna's figures, e.g. too few trials
                await send_new("cal_results_plot", key, lambda: message_figure(f"{FIGURES[kind][0]} cannot be drawn: {error}."))
                return
        if kind == "slice" and input.cal_figure_log():
            await send_new("cal_results_plot", (*key, "log"), lambda: log_objective(results[key]))
            return
        await send_new("cal_results_plot", key, results[key])

    def what_states():
        """{"what": (state, note)} of the form: the offsets and parameters ticked for a new calibration."""
        parameters, cells_ = len(chosen_parameters()), len(chosen_cells()) if input.cal_offsets() else 0
        what = _counted(cells_, parameters)
        return {"what": (DONE, what) if what else (TODO, None)}

    def calibration_states():
        """(name, {step: (state, note)} of every step) of the calibration running here, else of the one chosen under
        Calibrations: what it was made from is stored in it, so the steps up to What to calibrate are done; or (None,
        None) when there is none."""
        folder = shown()
        if not folder:
            return None, None
        name = Path(folder).name
        found = progress()
        if found is None:
            return name, {key: (DONE, "stored") for key in ("setup", "data", "model", "compared", "objectives", "what")} | {
                "created": (DONE, name), "run": (TODO, None), "results": (TODO, None)}
        record, rows, front_ = found
        objectives_ = record["objectives"]
        files = {Path(objective.get("data_raw") or objective["data"]).name for objective in objectives_}
        variables = sorted({objective["variable"] for objective in objectives_})
        cells_ = len((record.get("temperature") or {}).get("cells") or [])
        states = {
            "setup": (DONE, "stored with it"),
            "data": (DONE, f"{len(files)} file{'s' if len(files) != 1 else ''}, stored"),
            "model": (DONE, f"{', '.join(variables)}, stored"),
            "compared": (DONE, "stored"),
            "objectives": (DONE, f"{len(objectives_)} stored"),
            "what": (DONE, _counted(cells_, len(record.get("parameters", []))) or "stored"),
            "created": (DONE, name),
        }
        status = status_of(folder, record)
        cluster = read_cluster(folder)
        where = f" on {cluster['host']}" if cluster else ""
        completed = sum(row["state"] == "COMPLETE" for row in rows)
        trials = f"{completed} of {record['n_trials']} trials"
        if status in ("running", "queued"):
            states["run"] = (DOING, f"{status}{where}, {trials}")
        elif status == "finished":
            states["run"] = (DONE, f"finished{where}, {trials}")
        elif status == "created":
            states["run"] = (TODO, f"sent to {cluster['host']}: submit a job" if cluster else "Resume here, or send it")
        else:
            states["run"] = (DOING, f"{status}{where}: resume or submit, {trials}")
        states["results"] = results_state(status, completed, record["n_trials"], len(front_),
                                          cluster.get("refreshed") if cluster else None,
                                          any(o.get("limit") is not None for o in record["objectives"]))
        return name, states

    return SimpleNamespace(running=running, cancel=state.cancel, what=what_states, stored=calibration_states)
