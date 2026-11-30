"""Local Shiny interface: fixed grid and driving data, parameters on sliders, the real model behind Run."""

import asyncio
import os
import signal
import socket
from dataclasses import replace
from pathlib import Path

import plotly.graph_objects as go
import plotly.offline
from shiny import App, reactive, render, run_app, ui

from .basemap import load_basemap, load_terrain
from .config import ECOLOGY_OUTPUTS, ConfigError
from .driving import climatology, field_limits, open_field
from .cells import CellSizeError
from .grid import extent_key, load_grid, mask_like, read_grid
from .layout import (
    ANALYSIS_TABS, ASSETS, GUI_OUTPUT, HA_BELOW_ONE, OUTPUT_FLAGS, funders, help_tab, needed_outputs, no_run_yet, output_groups,
    output_label, output_switch_id, page_header, page_title, player_controls, run_tab, slider_grid, slider_tabs, tab_title, with_tip,
)
from .outcome import RunState, load_outcome, run_label, run_model, run_name_problem
from .parameters import shown_parameters, slider_parameters, slider_start, species_changes, species_spec, to_model, to_shown
from .species import ECOLOGY_DISEASE, VECTORS, model_said, vectors_for
from .plots import (
    BOX, COLOUR_MAPS, LAND, age_cumulative_figure, age_fit_figure, age_heterogeneity_figure, age_sex_figure, cell_figure, envelope_figure, grid_figure, map_figure, message_figure,
    MAX_DOTS, DOT_COLOURS, add_dot, default_dot, dot_label, move_dot, next_cells, remove_dot, send_figure, sig, snap_to_cell,
)
from .checks import driving_days, driving_problems
from .period import length_text, parse_day, period_days, spin_up_problem
from .region import region_problems
from .results import list_runs
from .calibration_progress import progress_server
from .calibration_run_ui import calibration_run_server, observation_outputs
from .calibration_ui import calibration_server, calibration_tab
from .sensitivity_ui import sensitivity_card, sensitivity_server
from .scripts import (
    BROWSER_HANDLER, CLOSED_HANDLER, DOTS_HANDLER, ECOLOGY_HANDLER, PARAMETER_MARKS, PARAMETER_STYLE, PLAYER, PLOT_HANDLER, HEADER_FIT, SLIDER_FORMAT, TAB_DOTS, THEME,
    PAGE_STYLE,
)
from .shapes import ShapeError, areas, name_field, outlines, read_shapes
from .setup import (
    OPTIONAL_FILES, REQUIRED_FILES, from_fields, from_manifest, create_folder, list_folder, region_from_fields, region_mode,
    save_setup, typed_path, usable_shapes,
)
from .growth import GrowthError, ceiling_needed, fit_growth, growth_over, percent, read_population
from .setup_ui import (
    AVAILABLE_MODEL, MODELS_TO_COME, vector_choices, DAILY_FILES, EXAMPLE_FOLDER, PREVIEW_FILES, PREVIEW_STYLE, REGION_BOXES, REGION_LAYERS, REGION_MONTHS, SUFFIX_NAMES, available_model, example_note_box, region_values,
    AUTO, age_values, country_choices, growth_percent, period_values, setup_problems, setup_tab, setup_value, year_choices,
)
from .worldpop import COUNTRIES, PRODUCTS, WorldPopError, cached_summary, describe, fitted_mortality, prepare, resolve_choice, year_label
from .variables import (
    AGE_KEY, age_choices, age_groups, preferred_variable, resolve_variable, variable_choices,
)


STATIC_MESSAGE = "This variable does not change over time: see the map."
HUMANS_PER_AGENT_RANGE = (0.5, 2)  # Outside it, tab 1 suggests a number of agents
FEW_AGENTS = 1000  # Below it, with HA above 1, tab 1 warns that the results will be noisy
REGION_MAP_TITLES = {
    "all": "The whole grid is simulated",
    "box": "Drag a rectangle to choose the subregion",
    "point": "Click a cell to choose the point",
}


def selected_flags(flags):
    """The output flags given, in the order of the Outputs card."""
    return tuple(flag for group in OUTPUT_FLAGS.values() for flag, _, _ in group if flag in flags)


def comparable(config):
    """A setup without the agents and seed, which a run takes as they are (HA and Seed are not applied): to tell whether
    the Setup tab is applied."""
    return replace(config, run={**config.run, "nagent": 0, "seed": 0})


def create_app(config):
    config, model_note = available_model(config)
    default_output = {flag for flags in OUTPUT_FLAGS.values() for flag, _, on in flags if on}
    initial_output = set(config.output) if config.output is not None else set(GUI_OUTPUT)

    app_ui = ui.page_fillable(
        {"class": "mobile-page"},
        # The header: the title row, then the tabs (moved into it by HEADER_FIT)
        ui.div(ui.div(page_title(ui.output_ui("header")), class_="container-fluid"), class_="navbar navbar-static-top"),
        ui.head_content(
            ui.tags.script(ui.HTML(THEME)),
            ui.tags.style(PAGE_STYLE),
            ui.tags.script(ui.HTML(plotly.offline.get_plotlyjs())),
            ui.tags.script(ui.HTML(PLAYER)),
            ui.tags.script(ui.HTML(PLOT_HANDLER)),
            ui.tags.script(ui.HTML(CLOSED_HANDLER)),
            ui.tags.style("#shiny-disconnected-overlay { display: none; }"),
            ui.tags.style(PARAMETER_STYLE),
            ui.tags.script(ui.HTML(PARAMETER_MARKS)),
            ui.tags.script(ui.HTML(SLIDER_FORMAT)),
            ui.tags.script(ui.HTML(BROWSER_HANDLER)),
            ui.tags.script(ui.HTML(HEADER_FIT)),
            ui.tags.script(ui.HTML(DOTS_HANDLER)),
            ui.tags.script(ui.HTML(TAB_DOTS)),
            ui.tags.script(ui.HTML(ECOLOGY_HANDLER)),
        ),
        ui.tags.main(
            ui.output_ui("status"),
            ui.navset_tab(
                ui.nav_panel(tab_title("1. Setup", "setup"), setup_tab(config), value="setup"),
                ui.nav_panel(
                    tab_title("2. Parameters & SA", "parameters"),
                    ui.layout_columns(
                        ui.card(
                            ui.card_header("Parameters for single runs"),
                            ui.p("Only the sliders you move are changed for the next run; the others keep their value.", class_="small text-muted mb-1"),
                            ui.output_ui("parameter_sliders"),
                            ui.div(ui.input_action_button("reset", "Reset parameters", class_="btn-lg"), class_="mt-3 text-center"),
                        ),
                        ui.card(
                            ui.card_header("Outputs"),
                            ui.p("What the next run writes: only what is ticked. Rainfall and temperature are always written; fields by "
                                 "age give large files.", class_="small text-muted mb-1"),
                            ui.output_ui("outputs_needed"),
                            *output_groups(initial_output),
                        ),
                        col_widths=(7, 5),
                        class_="mt-3",
                    ),
                    ui.div(
                        ui.input_action_button("apply_parameters", with_tip("Apply parameters & outputs", "Runs, sensitivity analyses "
                                               "and calibrations use the parameters and outputs applied."), class_="btn-primary btn-lg"),
                        ui.output_ui("parameters_state"),
                        class_="mt-3 text-center",
                    ),
                    sensitivity_card(),
                    value="parameters",
                ),
                ui.nav_panel("3. Run", run_tab(), value="run"),
                ui.nav_panel(
                    "4. Results",
                    ui.div(ui.output_ui("run_summary"), class_="mt-3"),
                    ui.card(
                        ui.layout_columns(
                            ui.div(ui.input_select("variable", "Variable", {}), ui.output_ui("age_choice")),
                            ui.output_ui("seed_choice"),
                            ui.div(
                                ui.input_slider("day", ui.TagList("Day ", ui.tags.span(id="day_date", class_="ms-1")), min=1, max=max(config.run["nstep"], 2), value=1, step=1, width="100%"),
                                player_controls(),
                            ),
                            col_widths=(3, 2, 7),
                        ),
                        ui.accordion(
                            ui.accordion_panel(
                                "Map display: colours, range and terrain",
                                ui.layout_columns(
                                    ui.input_select("colour_map", "Colour map", list(COLOUR_MAPS)),
                                    ui.input_radio_buttons("scale", "Scale", {"linear": "Linear", "log": "Log"}, inline=True),
                                    ui.input_numeric("vmin", "Minimum", value=None, step="any"),
                                    ui.input_numeric("vmax", "Maximum", value=None, step="any"),
                                    ui.div(ui.input_action_button("auto_range", "Automatic range", class_="btn-sm"), class_="pt-4"),
                                    col_widths=(2, 2, 2, 2, 3),
                                ),
                                ui.input_switch("terrain", with_tip("Terrain", "The relief, as a shading over the map: slopes facing away from the light (northwest) darker, those facing it lighter. Downloaded the first time it is used for an area."), value=False),
                                ui.output_ui("terrain_status"),
                            ),
                            open=False,
                        ),
                        ui.p("Click a cell on the map for its time series below, and a second cell to compare. "
                             "Drag to zoom, double-click to see the whole grid again.", class_="small text-muted mb-0"),
                        ui.div(id="map", style="height: 680px;"),
                        ui.div(id="cell_plot", style="height: 300px;"),
                        ui.panel_conditional("input.seed_band", ui.div(id="envelope_plot", style="height: 340px;")),
                    ),
                    value="results",
                ),
                ui.nav_menu(
                    "Analysis (to come)",
                    *[ui.nav_panel(name, ui.p(text, class_="text-muted mt-3")) for name, text in ANALYSIS_TABS],
                ),
                ui.nav_panel("Calibration (in development)", calibration_tab(), value="calibration"),
                ui.nav_panel("Help", help_tab(), value="help"),
                id="tab",
                selected="setup",
            ),
            funders(),
            class_="mobile-main",
        ),
        padding=0,
        gap=0,
        title="MoBILE - GUI",
    )

    def server(input, output, session):
        current = reactive.value(None)
        selected_cells = reactive.value([])
        runs_changed = reactive.value(0)
        range_overrides = reactive.value({})  # {(menu entry, scale): (minimum, maximum)} set by hand
        state = RunState()
        setup = reactive.value(config)  # The applied settings of the Setup panel
        setup_problem = reactive.value(None)
        if model_note:
            ui.notification_show(model_note, type="warning", duration=None)
        browse = reactive.value(None)  # {"field", "kind", "folder"} of the open file browser

        @reactive.calc
        def grid():
            return load_grid(setup())

        # (vecID, ecology) of the setup applied: the sliders follow it. Set only when it changes, so that applying any
        # other setup leaves the sliders, and the parameter lists of the analyses, as they are
        species_key = reactive.value((config.run["vecID"], config.ecology))

        def slider_specs(vec, ecology):
            """A slider starts at the default compiled into the model for the vector species, in the units shown. Its range
            includes that value: a slider cannot start outside it."""
            specs = slider_parameters(vec, ecology)
            defaults = {name: slider_start(name, vec) for name in specs}
            sliders = {name: {**spec, "min": min(spec["min"], defaults[name]), "max": max(spec["max"], defaults[name])}
                       for name, spec in specs.items()}
            return {"sliders": sliders, "defaults": defaults}

        @reactive.calc
        def slider_setup():
            """The sliders a run, an analysis or a calibration uses: those of the species, and in the vector-ecology-only
            mode only the tabs of the vectors, water and interventions."""
            return slider_specs(*species_key())

        # Made also while their tab is hidden: a run takes the values of the sliders, and those of a loaded
        # run are set on them, before the tab is ever opened. Made once, with every tab: a new species moves its
        # sliders (follow_species), and the ecology-only mode hides the tabs it does not use
        @output(suspend_when_hidden=False)
        @render.ui
        def parameter_sliders():
            with reactive.isolate():
                sliders = slider_specs(species_key()[0], False)
            return slider_tabs(sliders["sliders"], sliders["defaults"])

        @reactive.effect
        async def send_slider_decimals():
            sliders = slider_setup()["sliders"]
            await session.send_custom_message("slider_decimals", {f"param_{n}": slider_grid(s)[3] for n, s in sliders.items()})
            starts = {f"param_{name}": {"start": round(value, slider_grid(sliders[name])[3]), "step": slider_grid(sliders[name])[2]}
                      for name, value in slider_setup()["defaults"].items()}
            await session.send_custom_message("slider_starts", starts)

        @reactive.effect
        async def send_ecology_only():
            on = species_key()[1]
            await session.send_custom_message("ecology_only", on)
            with reactive.isolate():
                tab = input.param_tab() if "param_tab" in input else None
            if on and tab in ("Human", "Demography"):  # Hidden then: show the first tab it uses
                ui.update_navset("param_tab", selected="Vector")

        @render.ui
        def header():
            return page_header(setup())

        def selected_output():
            """The outputs ticked; in the vector-ecology-only mode only those it writes (the others are hidden)."""
            ecology = species_key()[1]
            return selected_flags({flag for group in OUTPUT_FLAGS.values() for flag, _, _ in group
                                   if input[output_switch_id(flag)]() and (not ecology or flag in ECOLOGY_OUTPUTS)})

        def overrides():
            """Sliders moved from their start, in the units of the model; the others keep the compiled default."""
            moved = {}
            sliders = slider_setup()
            for name, spec in sliders["sliders"].items():
                if f"param_{name}" not in input:
                    continue
                value = input[f"param_{name}"]()
                _, _, step, decimals = slider_grid(spec)
                # A slider starts at the default snapped to its step
                if abs(value - round(sliders["defaults"][name], decimals)) >= step / 2:
                    moved[name] = to_model(name, round(float(value), decimals))
            return moved

        def grid_key():
            return extent_key(grid()["lon"], grid()["lat"])

        # The parameters and outputs applied: what runs, analyses and calibrations use (Apply parameters & outputs)
        applied = reactive.value({"overrides": {}, "output": selected_flags(initial_output)})

        def applied_overrides():
            return applied()["overrides"]

        def applied_output():
            return applied()["output"]

        @reactive.calc
        def parameters_problems():
            """What makes the parameters and outputs shown invalid: an output an objective or the observational model needs
            not ticked; with population growth in the setup applied, a growth_ratio_ceiling too low for it."""
            needed, _ = needed_outputs([*calibration.objectives(), *calibration.views()])
            for flag, names in observation_outputs(input.cal_observation()).items():
                needed.setdefault(flag, []).extend(names)
            shown = set(selected_output())
            found = [f"Tick {output_label(flag)}: needed by {', '.join(names)}" for flag, names in needed.items() if flag not in shown]
            growth = setup().inputs.get("growth") or 0
            period = period_values(setup())
            if growth and period is not None:
                need, ceiling = ceiling_needed(growth, period[2], period[3]), shown_ceiling()
                if ceiling < need:
                    found.append(f"growth_ratio_ceiling (Demography) is {ceiling:g}: with the population growing {percent(growth)}, "
                                 f"×{growth_over(growth, period[2], period[3]):.3f} over the period, it needs {need:g} or more "
                                 f"(room for the agents born)")
            return found

        def shown_ceiling():
            """growth_ratio_ceiling as the slider shows it (its compiled default if not moved), or 1 without the slider."""
            name = "growth_ratio_ceiling"
            if name in overrides():
                return overrides()[name]
            default = slider_setup()["defaults"].get(name)
            return 1.0 if default is None else to_model(name, default)

        @reactive.calc
        def parameters_changed():
            return overrides() != applied_overrides() or selected_output() != applied_output()

        def not_applied():
            """Why nothing can run with the parameters and outputs shown, or None."""
            if parameters_problems() or parameters_changed():
                return ("The parameters & outputs shown are not applied: press Apply parameters & outputs (tab 2. Parameters & SA) "
                        "first.")
            return None

        @reactive.effect
        @reactive.event(input.apply_parameters)
        def apply_parameters():
            if parameters_problems():
                ui.notification_show(". ".join(parameters_problems()) + ".", type="error")
                return
            applied.set({"overrides": overrides(), "output": selected_output()})
            ui.notification_show("Parameters & outputs applied.", type="message", duration=3)
            ui.update_navset("tab", selected="run")

        @render.ui
        def parameters_state():
            if parameters_problems():
                return ui.p("Invalid: " + ". ".join(parameters_problems()) + ".", class_="small text-danger mt-1 mb-0")
            if parameters_changed():
                return ui.p("Changed set, not applied.", class_="small text-warning-emphasis mt-1 mb-0")
            moved, written = len(applied_overrides()), [output_label(flag) for flag in applied_output()]
            return ui.p(f"Applied set: {moved} parameter{'s' * (moved != 1)} changed from the default; outputs: "
                        f"{', '.join(written) or 'none'} (and rainfall and temperature).", class_="small text-muted mt-1 mb-0")

        @render.ui
        def outputs_needed():
            needed, unknown = needed_outputs([*calibration.objectives(), *calibration.views()])
            if not needed and not unknown:
                return None
            shown = set(selected_output())
            lines = [ui.tags.li(f"{output_label(flag)}: needed by {', '.join(names)}",
                                class_="text-danger" if flag not in shown else None) for flag, names in needed.items()]
            lines += [ui.tags.li(f"{name}: its variable is not written by any of these outputs", class_="text-danger") for name in unknown]
            return ui.div(ui.tags.strong("For the calibration's objectives and views", class_="small"), ui.tags.ul(*lines, class_="small mb-1"))

        @reactive.calc
        def setup_state():
            """("applied", "changed" or "problem", what it means) of the Setup tab: its boxes against the setup applied."""
            new, problems = typed_setup()
            if problems:
                return "problem", "Problem in setup"
            return ("applied", "Applied setup") if comparable(new) == comparable(setup()) else ("changed", "Not applied")

        @reactive.effect
        async def send_tab_dots():
            setup_dot = list(setup_state())
            parameters = (["problem", "Invalid"] if parameters_problems() else
                          ["changed", "Changed set, not applied"] if parameters_changed() else ["applied", "Applied set"])
            await session.send_custom_message("tab_dots", {"setup": setup_dot, "parameters": parameters})

        pending_agents = reactive.value(None)  # The agents of a template, for HA once its setup is applied

        def load_template(record):
            """Fill tab 1 with the setup of a calibration, the sliders with its fixed parameters, and HA for its number of
            agents (now if its grid is that of the setup applied, else once its setup is applied). [What it says]."""
            notes, stored = [], record["setup"]
            try:
                config = from_fields(setup().mobile, stored["project"], stored["runs_dir"], stored["run"], stored["inputs"],
                                     stored.get("region"), stored.get("period"), stored.get("age_structure"),
                                     usable_shapes(stored.get("shapes")))
            except ConfigError as error:
                config = None
                notes.append(f"its setup cannot be filled in tab 1: {'; '.join(setup_problems(error))}")
            if config is not None:
                show_setup_fields(config)
                if comparable(config) != comparable(setup()):
                    notes.append("its setup is in the boxes of tab 1: press Apply setup there")
                pending_species.set(None)
                vec = config.run["vecID"]
                if vec != species_key()[0]:
                    # Its own species' values, put on the sliders once its setup is applied (follow_species)
                    pending_species.set({"vec": vec, "values": {name: float(value) for name, value in record.get("params", {}).items()
                                                                if name in species_changes(vec, species_key()[0])
                                                                and name not in {p["name"] for p in record.get("parameters", [])}}})
                    notes.append(f"its species, {VECTORS[vec][0]}, and its values on the sliders follow when its setup is applied")
            calibrated = {parameter["name"] for parameter in record.get("parameters", [])}
            pending_sliders.set({name: float(value) for name, value in record.get("params", {}).items() if name not in calibrated})
            notes.append("its fixed parameters are on the sliders and the outputs its objectives need ticked, the others off: "
                         "press Apply parameters & outputs in tab 2")
            nagent = stored["run"].get("nagent")
            pending_agents.set(None)
            if nagent and config is not None:
                if (config.inputs["pop_file"], config.region) == (setup().inputs["pop_file"], setup().region):
                    ui.update_numeric("ha", value=ha_for(nagent))
                    notes.append(f"HA set for its {nagent:,} agents")
                else:
                    pending_agents.set(nagent)
                    notes.append(f"HA will be set for its {nagent:,} agents when its setup is applied")
            return notes

        @reactive.effect
        @reactive.event(setup)
        def take_pending_agents():
            nagent = pending_agents()
            if nagent:
                pending_agents.set(None)
                ui.update_numeric("ha", value=ha_for(nagent))
                ui.notification_show(f"HA set for the template's {nagent:,} agents.", type="message", duration=6)

        analysis = sensitivity_server(
            input, output, session, setup, slider_setup, applied_overrides, applied_output, not_applied,
            lambda: run_task.status() == "running" or calibrating.running(),  # calibrating is defined further down
            lambda: agents(), lambda: 1.0 if setup().ecology else input.ha(),  # agents is defined further down
        )

        basemap_for = reactive.value(None)  # The grid the basemap and the terrain were asked for
        terrain_for = reactive.value(None)

        @reactive.extended_task
        async def basemap_task(lon, lat):
            return await asyncio.to_thread(load_basemap, lon, lat)

        @reactive.effect
        def fetch_basemap():
            key = grid_key()
            with reactive.isolate():
                if basemap_for() == key:
                    return
                basemap_for.set(key)
                basemap_task.invoke(grid()["lon"], grid()["lat"])

        @reactive.extended_task
        async def terrain_task(lon, lat):
            return await asyncio.to_thread(load_terrain, lon, lat, LAND)

        @reactive.effect
        def fetch_terrain():
            if not input.terrain() or basemap() is None:
                return
            key = grid_key()
            with reactive.isolate():
                # Again for another grid, or when the last download failed
                failed = terrain_task.status() == "success" and terrain_task.result() is None
                if terrain_for() != key or failed:
                    terrain_for.set(key)
                    terrain_task.invoke(grid()["lon"], grid()["lat"])

        @reactive.effect
        def report_terrain():
            # Only when a download ends: the outcome of an earlier one must not stop a new attempt
            if terrain_task.status() == "success" and terrain_task.result() is None:
                with reactive.isolate():
                    if input.terrain():
                        terrain_unavailable()

        @reactive.effect
        def report_no_basemap():
            if input.terrain() and basemap_task.status() == "success" and basemap_task.result() is None:
                terrain_unavailable()

        def terrain_unavailable():
            ui.notification_show("Terrain could not be downloaded. Check the connection and try again.", type="warning")
            ui.update_switch("terrain", value=False)

        @render.ui
        def terrain_status():
            downloading = basemap_task.status() == "running" or terrain_task.status() == "running"
            if not input.terrain() or not downloading:
                return None
            return ui.div(
                ui.tags.span(class_="spinner-border spinner-border-sm me-1", role="status"),
                "Downloading terrain, about a minute…",
                class_="small",
            )

        def terrain():
            """Shaded relief when the switch is on and it is ready, otherwise None."""
            if input.terrain() and terrain_task.status() == "success" and terrain_for() == grid_key():
                return terrain_task.result()
            return None

        def basemap():
            """None until it is ready, and if it cannot be obtained: the map is then plain."""
            return basemap_task.result() if basemap_task.status() == "success" and basemap_for() == grid_key() else None

        @ui.bind_task_button(button_id="run")
        @reactive.extended_task
        async def run_task(run_config, seeds, name):
            return await asyncio.to_thread(run_model, run_config, seeds, state, name)

        @reactive.effect
        @reactive.event(input.run)
        def start_run():
            ecology = setup().ecology  # No agents then: HA is hidden, and the run keeps the setup's number
            nagent, seed = agents() or (setup().run["nagent"] if ecology else None), input.seed()
            n_seeds = input.n_seeds() if input.seed_band() else 1
            if not all(isinstance(value, int) and value >= 1 for value in (nagent, seed, n_seeds)):
                ui.notification_show("HA must be positive, and the seed and number of seeds positive integers.", type="error")
                return
            if not ecology and input.ha() < 1:
                ui.notification_show(HA_BELOW_ONE, type="error")
                return
            if not_applied():
                ui.notification_show(not_applied(), type="error")
                return
            if analysis.running() or calibrating.running():
                ui.notification_show("An analysis or calibration is running: wait for it, or cancel it, before a single run.", type="warning")
                return
            try:
                run_config = replace(setup(), params={**setup().params, **applied_overrides()}, output=applied_output()).with_run(nagent=nagent, seed=seed)
            except ConfigError as error:
                ui.notification_show(str(error), type="error")
                return
            name = input.run_name().strip()
            problem = run_name_problem(name, setup().runs_dir)
            if problem:
                ui.notification_show(problem, type="error")
                return
            save_setup(run_config)
            state.update(cancelled=False, message="Starting", fraction=None, runner=None)
            run_task.invoke(run_config, [seed + i for i in range(n_seeds)], name or None)
            # So that the next run does not take the same name
            ui.update_text("run_name", value="")
            ui.update_navset("tab", selected="results")

        @reactive.effect
        def enable_cancel():
            ui.update_action_button("cancel", disabled=run_task.status() != "running")

        @reactive.effect
        @reactive.event(input.cancel)
        def cancel_run():
            state.update(cancelled=True)
            if state.runner is not None:
                state.runner.cancel()

        async def close_app():
            """Stop any run, analysis or calibration, tell the browser, then stop the server as Ctrl+C does."""
            analysis.cancel()
            calibrating.cancel()
            state.update(cancelled=True)
            if state.runner is not None:
                state.runner.cancel()
            await session.send_custom_message("closed", {})
            asyncio.get_running_loop().call_later(0.5, os.kill, os.getpid(), signal.SIGINT)

        @reactive.effect
        @reactive.event(input.close)
        async def ask_to_close():
            if run_task.status() != "running" and not analysis.running() and not calibrating.running():
                await close_app()
                return
            ui.modal_show(
                ui.modal(
                    "A run, sensitivity analysis or calibration is in progress. Closing the GUI will cancel it; an analysis or a "
                    "calibration can be resumed later.",
                    title="Close the GUI?",
                    footer=ui.TagList(ui.modal_button("Keep running"), ui.input_action_button("close_confirmed", "Cancel run and close")),
                )
            )

        @reactive.effect
        @reactive.event(input.close_confirmed)
        async def close_confirmed():
            await close_app()

        @reactive.effect
        def collect_result():
            if run_task.status() == "success":
                outcome = run_task.result()
                with reactive.isolate():
                    show(outcome)
                    runs_changed.set(runs_changed() + 1)

        def show(outcome):
            current.set(outcome)
            if outcome.seeds:
                ui.update_slider("day", max=outcome.days, value=min(input.day(), outcome.days))
                ui.update_select(
                    "variable",
                    choices=variable_choices(outcome.variables),
                    selected=preferred_variable(outcome.variables, input.variable()),
                )

        def available_runs():
            # Runs on any grid: loading one also restores the setup it was made with
            return list_runs(setup().runs_dir)

        @reactive.effect
        def refresh_previous_runs():
            runs_changed()
            ui.update_select(
                "previous_run",
                choices={folder: run_label(folder, manifest) for folder, manifest in available_runs().items()},
            )

        @render.text
        def runs_folder():
            return f"In {setup().runs_dir}"

        @reactive.effect
        @reactive.event(input.load)
        def load_previous_run():
            if run_task.status() == "running":
                ui.notification_show("Wait for the run to finish, or cancel it, before loading another.", type="warning")
                return
            folder = input.previous_run()
            manifest = available_runs().get(folder)
            if manifest is None:
                ui.notification_show("No run selected, or its output is no longer there.", type="warning")
                return
            try:
                restored = from_manifest(manifest, setup())
            except ConfigError as error:
                ui.notification_show("Could not restore the setup of this run: " + "; ".join(setup_problems(error)), type="error")
                return
            try:
                outcome = load_outcome(folder, manifest)
            except (KeyError, OSError, RuntimeError) as error:
                ui.notification_show(f"Could not load this run: {error}", type="error")
                return
            restored, model_note_for_run = available_model(restored)
            adopt(restored, keep_outcome=True)
            if model_note_for_run:
                ui.notification_show(model_note_for_run, type="warning", duration=None)
            show(outcome)
            ui.update_navset("tab", selected="results")
            ui.update_numeric("ha", value=ha_for(outcome.nagent))
            ui.update_numeric("seed", value=outcome.seeds[0])
            ui.update_switch("seed_band", value=len(outcome.seeds) > 1)
            if len(outcome.seeds) > 1:
                ui.update_numeric("n_seeds", value=len(outcome.seeds))
            # After the sliders of the restored setup are made
            pending_sliders.set(dict(outcome.overrides))
            written = manifest.get("output")
            written = default_output if written is None else set(written)
            for group in OUTPUT_FLAGS.values():
                for flag, _, _ in group:
                    ui.update_switch(output_switch_id(flag), value=flag in written)
            # Applied as the setup is: the parameters and outputs the results shown were made with
            applied.set({"overrides": dict(outcome.overrides), "output": selected_flags(written)})

        @reactive.effect
        @reactive.event(input.reset)
        def reset_sliders():
            for name, value in slider_setup()["defaults"].items():
                ui.update_slider(f"param_{name}", value=value)

        pending_sliders = reactive.value(None)  # Values of a loaded run, set once its sliders exist

        @reactive.effect
        def restore_sliders():
            moved = pending_sliders()
            if moved is None:
                return
            sliders = slider_setup()
            if not all(f"param_{name}" in input for name in sliders["sliders"]):
                reactive.invalidate_later(0.2)
                return
            with reactive.isolate():
                pending_sliders.set(None)
            for name, value in sliders["defaults"].items():
                ui.update_slider(f"param_{name}", value=to_shown(name, moved[name]) if name in moved else value)

        def adopt(new, keep_outcome=False):
            """Apply a setup: the grid, map, sliders and runs follow it, and it is remembered."""
            old = setup()
            setup_problem.set(None)
            if new == old:
                return
            grid_changed = (old.inputs["pop_file"], old.region) != (new.inputs["pop_file"], new.region)
            with reactive.isolate():
                before = species_key()
            if new.run["vecID"] != before[0]:
                follow_species(before[0], new.run["vecID"])
            if (new.run["vecID"], new.ecology) != before:
                species_key.set((new.run["vecID"], new.ecology))
            setup.set(new)
            save_setup(replace(new, run={**new.run, "nagent": agents() or new.run["nagent"], "seed": input.seed() or new.run["seed"]}))
            show_setup_fields(new)
            if grid_changed and not keep_outcome:
                current.set(None)
                selected_cells.set([])
                range_overrides.set({})

        @reactive.effect
        @reactive.event(input.setup_ecology, input.setup_disID, ignore_init=True)
        def offer_vectors():
            """The vector row follows the disease, or offers every species in the vector-ecology-only mode; the species
            chosen stays if still offered, else the disease's first."""
            ecology, disease = bool(input.setup_ecology()), int(input.setup_disID())
            offered = vectors_for(disease, ecology)
            with reactive.isolate():
                chosen = int(input.setup_vecID() or offered[0])
            ui.update_radio_buttons("setup_vecID", choices=vector_choices(disease, ecology),
                                    selected=str(chosen if chosen in offered else offered[0]), inline=True)

        @render.ui
        def setup_vector_note():
            """Under the menu: a species not evaluated, how to reach Aedes, and what applying a new species changes."""
            vec = int(input.setup_vecID() or 0)
            notes = []
            if vec in VECTORS and VECTORS[vec][1]:
                notes.append(ui.p(f"⚠ {VECTORS[vec][0]} is {VECTORS[vec][1]}: its values in VECTRI have not been checked against "
                                  "data.", class_="small mb-1", style="color: var(--bs-warning-text-emphasis);"))
            if not input.setup_ecology():
                notes.append(ui.p("Aedes (Ae. albopictus, Ae. aegypti): turn on Vector ecology only; the dengue model is not "
                                  "written yet.", class_="small text-muted mb-1"))
            before = setup().run["vecID"]
            if vec in VECTORS and vec != before:
                changes = species_changes(vec, before)
                said = ", ".join(f"{name} {new:g}" for name, (_, new) in changes.items())
                notes.append(ui.p(f"Apply setup puts {VECTORS[vec][0]}'s values on {len(changes)} sliders (tab 2): {said}."
                                  if changes else f"{VECTORS[vec][0]} has the same slider values as {VECTORS[before][0]}.",
                                  class_="small text-muted mb-1"))
            return ui.TagList(*notes)

        pending_species = reactive.value(None)  # {vec, values} of a template's species parameters, once its setup is applied

        def follow_species(before, now):
            """A new vector species: its values on the sliders whose default it changes, with their ranges, and a note.
            A template's values are put on them instead when its species is the one applied (pending_species)."""
            changes = species_changes(now, before)
            with reactive.isolate():
                held = pending_species()
            pending_species.set(None)
            kept = held["values"] if held and held["vec"] == now else {}
            sliders = slider_specs(now, False)["sliders"]
            for name in changes:
                low, high, step, _ = slider_grid(sliders[name])
                value = to_shown(name, kept[name]) if name in kept else slider_start(name, now)
                ui.update_slider(f"param_{name}", value=value, min=low, max=high, step=step)
            with reactive.isolate():
                old = applied()
            # Moved for the species before, so no longer: the sliders now start at the new species' values
            applied.set({**old, "overrides": {name: value for name, value in old["overrides"].items() if name not in changes}})
            if changes:
                ui.notification_show(species_note(now, changes, kept), type="message", duration=12)

        def species_note(vec, changes, kept=()):
            said = ", ".join(f"{name} {new:g} (was {old:g})" for name, (old, new) in changes.items() if name not in kept)
            parts = [f"{VECTORS[vec][0]}: its values are on the sliders"] + ([said] if said else [])
            if kept:
                parts.append(f"the template's values on {', '.join(kept)}")
            widened = [name for name in changes if (species_spec(name, vec)["min"], species_spec(name, vec)["max"]) !=
                       (shown_parameters()[name]["min"], shown_parameters()[name]["max"])]
            if widened:
                parts.append(f"range ±50 % of its value, a placeholder, for {', '.join(widened)}")
            return "; ".join(parts) + "."

        def show_setup_fields(config):
            ui.update_text("setup_project", value=config.project)
            ui.update_text("setup_runs_dir", value=str(config.runs_dir))
            for key, _, _ in (*REQUIRED_FILES, *OPTIONAL_FILES):
                ui.update_text(f"setup_{key}", value=setup_value(config, key))
            disease = config.run["disID"] if config.run["disID"] not in MODELS_TO_COME else AVAILABLE_MODEL
            ui.update_switch("setup_ecology", value=config.ecology)
            ui.update_radio_buttons("setup_disID", selected=str(disease))
            ui.update_radio_buttons("setup_vecID", choices=vector_choices(disease, config.ecology), selected=str(config.run["vecID"]),
                                    inline=True)
            product, country, year = age_values(config)
            ui.update_select("setup_age_product", selected=product)
            ui.update_select("setup_age_country", choices=country_choices(product), selected=country)
            ui.update_select("setup_age_year", choices=year_choices(product), selected=year)
            values = period_values(config)
            if values is not None:
                first, last, start, end = values
                ui.update_date("setup_start", value=start, min=first, max=last)
                ui.update_date("setup_end", value=end, min=first, max=last)
            ui.update_switch("setup_spin_up", value=config.run["spin_up"] == 1)
            ui.update_numeric("setup_threads", value=config.run["threads"])
            mode, values = region_values(config)
            ui.update_radio_buttons("setup_region", selected=mode)
            for key, value in values.items():
                ui.update_numeric(f"setup_{key}", value=value)
            ui.update_switch("setup_counterfactual", value=config.inputs.get("counterfactual") == 1)
            ui.update_text("setup_shapes_file", value=(config.shapes or {}).get("file", ""))
            ui.update_switch("setup_growth", value=bool(config.inputs.get("growth")))
            ui.update_numeric("setup_growth_percent", value=growth_percent(config))

        @reactive.calc
        def typed_setup():
            """(the setup as the boxes of the Setup tab say, or None, and what stops it being applied)."""
            typed = typed_days()
            if typed is not None and typed[2]:
                return None, [f"Period: {typed[2]}"]
            # Also the whole driving data, which the configuration does not count
            spin_up = spin_up_problem(int(input.setup_spin_up()), typed and (typed[1] - typed[0]).days + 1)
            if spin_up:
                return None, [f"Period: {spin_up}"]
            period = None
            if typed is not None and (typed[0], typed[1]) != tuple(parse_day(day) for day in driving_span()):
                period = {"start": typed[0].isoformat(), "end": typed[1].isoformat()}
            ecology = bool(input.setup_ecology())
            run = {
                "disID": ECOLOGY_DISEASE if ecology else int(input.setup_disID()),
                "vecID": int(input.setup_vecID() or 0),
                "ecology": int(ecology),
                "mob": setup().run["mob"],
                "nstep": 0 if period is None else period_days(period),
                "spin_up": 1 if input.setup_spin_up() else 0,
                "nagent": agents() or setup().run["nagent"],
                "seed": input.seed(),
                "threads": input.setup_threads(),
            }
            files = {key: input[f"setup_{key}"]() for key, _, _ in (*REQUIRED_FILES, *OPTIONAL_FILES)}
            files["counterfactual"] = 1 if input.setup_counterfactual() else 0
            files["growth"] = typed_growth()
            if ecology:  # No people: the demography boxes are hidden, and not used
                files.update({key: "" for key, _, _ in OPTIONAL_FILES}, counterfactual=0, growth=0)
            try:
                new = from_fields(setup().mobile, input.setup_project(), input.setup_runs_dir(), run, files, typed_region(), period,
                                  typed_age(), typed_shapes())
            except ConfigError as error:
                return None, setup_problems(error)
            problem = typed_region_grid()[2]
            if new.region is not None and problem:
                return None, [f"Region: {problem}"]
            return new, []

        @reactive.effect
        @reactive.event(input.apply_setup)
        def apply_setup():
            if run_task.status() == "running" or analysis.running() or calibrating.running():
                ui.notification_show("Wait for the run, analysis or calibration to finish, or cancel it, before changing the setup.",
                                     type="warning")
                return
            new, problems = typed_setup()
            if problems:
                setup_problem.set(problems)
                return
            problems = driving_problems(new.inputs)
            if problems:
                pending_setup.set(new)
                ui.modal_show(ui.modal(
                    ui.p("The driving files may not work together:"),
                    ui.tags.ul(*[ui.tags.li(problem) for problem in problems]),
                    ui.p("A run with these files may stop, or give results in the wrong units.", class_="mb-0"),
                    title="Check the driving files",
                    footer=[ui.input_action_button("apply_anyway", "Apply anyway", class_="btn-warning"),
                            ui.modal_button("Go back and change the files")],
                    easy_close=True,
                ))
                return
            finish_apply(new)

        pending_setup = reactive.value(None)  # The setup waiting for an answer to the warning on the driving files

        @reactive.effect
        @reactive.event(input.apply_anyway)
        def apply_anyway():
            new = pending_setup()
            ui.modal_remove()
            if new is not None:
                pending_setup.set(None)
                finish_apply(new)

        def finish_apply(new):
            choice = new.age_choice()
            if cached_summary(**choice) is None:
                # Downloaded and analysed once, before the setup is applied
                age_progress.update(done=0, total=0, cancelled=False)
                age_pending.set(new)
                age_task.invoke(choice)
                ui.modal_show(ui.modal(
                    ui.p(f"The age structure of {COUNTRIES[choice['country']]} {year_label(choice['year'], choice['product'])} is downloaded from WorldPop and "
                         "analysed, once: from a few to a few hundred megabytes, depending on the country. The setup is applied when it is done."),
                    ui.output_ui("age_download_status"),
                    title="Age structure from WorldPop",
                    footer=ui.input_action_button("age_download_cancel", "Cancel", class_="btn-outline-secondary"),
                    easy_close=False,
                ))
                return
            adopt(new)
            ui.notification_show("Setup applied.", type="message", duration=3)
            ui.update_navset("tab", selected="parameters")

        # The download and analysis of an age structure: {done, total} rasters and whether it was cancelled,
        # written by the thread of the task and read by the page
        age_progress = {"done": 0, "total": 0, "cancelled": False}
        age_pending = reactive.value(None)  # The setup applied once its age structure is ready

        def prepare_age(choice):
            try:
                return prepare(**choice, progress=lambda done, total: age_progress.update(done=done, total=total),
                               cancelled=lambda: age_progress["cancelled"]), None
            except (WorldPopError, OSError, ValueError, RuntimeError) as error:
                return None, str(error)

        @reactive.extended_task
        async def age_task(choice):
            return await asyncio.to_thread(prepare_age, choice)

        @render.ui
        def age_download_status():
            if age_task.status() == "running":
                reactive.invalidate_later(0.5)
            done, total = age_progress["done"], age_progress["total"]
            return ui.p(f"Rasters downloaded and read: {done} of {total or 36}.", class_="mb-0")

        @reactive.effect
        @reactive.event(input.age_download_cancel)
        def cancel_age_download():
            age_progress["cancelled"] = True

        @reactive.effect
        def age_downloaded():
            if age_task.status() not in ("success", "error"):
                return
            with reactive.isolate():
                new = age_pending()
                if new is None:
                    return
                age_pending.set(None)
                ui.modal_remove()
                summary, problem = age_task.result() if age_task.status() == "success" else (None, "the download failed")
                if summary is None:
                    if not age_progress["cancelled"]:
                        setup_problem.set([f"Age structure: {problem}"])
                    return
                adopt(new)
                ui.notification_show("Setup applied.", type="message", duration=3)
                ui.update_navset("tab", selected="parameters")

        def typed_age():
            """The age structure in the menus of the Setup tab, {product, country, year}; None for those chosen from the period."""
            product, year = input.setup_age_product(), input.setup_age_year()
            return {"product": None if product in (None, "", AUTO) else product, "country": input.setup_age_country(),
                    "year": None if year in (None, "", AUTO) else int(year)}

        def typed_age_resolved():
            """{product, country, year} the menus give, with those chosen from the start of the typed period."""
            typed = typed_days()
            return resolve_choice(typed_age(), typed[0].year if typed is not None else 0)

        @reactive.effect
        @reactive.event(input.setup_age_product)
        def age_product_changed():
            """The countries and years of the product chosen, keeping those chosen before where the product has them."""
            product = input.setup_age_product()
            with reactive.isolate():
                country, year = input.setup_age_country(), input.setup_age_year()
            countries, years = country_choices(product), year_choices(product)
            flat_years = {key for value in years.values() for key in (value if isinstance(value, dict) else {})} | set(years)
            ui.update_select("setup_age_country", choices=countries, selected=country if country in countries else "SEN")
            ui.update_select("setup_age_year", choices=years, selected=year if year in flat_years else AUTO)

        @render.ui
        def age_source():
            product = PRODUCTS[typed_age_resolved()["product"]]
            return ui.p("Source: ", ui.tags.a(product["source"], href=product["source"], target="_blank", rel="noopener"),
                        class_="small text-muted mb-2")

        @render.ui
        def age_status():
            choice = typed_age_resolved()
            year = choice["year"]
            name = (f"{COUNTRIES.get(choice['country'], choice['country'])} {year_label(year, choice['product'])}, "
                    f"WorldPop {choice['product']}")
            if cached_summary(choice["product"], choice["country"], year) is not None:
                return ui.p(f"{name}: ready.", class_="small text-muted mb-0")
            return ui.p(f"{name}: not downloaded yet; it is downloaded from WorldPop and analysed with Apply setup, once.",
                        class_="small text-muted mb-0")

        @reactive.calc
        def age_summary():
            """The age structure of the applied setup, or None if it is not ready."""
            try:
                return cached_summary(**setup().age_choice())
            except (OSError, ValueError, KeyError, TypeError):
                return None

        @render.ui
        def age_card_summary():
            summary = age_summary()
            if summary is None:
                return ui.p("The age structure of the setup is not ready: press Apply setup.", class_="small text-muted")
            people = summary["people"]["f"] + summary["people"]["m"]
            return ui.p(f"{describe(summary)}: {people:,.0f} people in {summary['cells']:,} cells of 1 km. Fitted mortality "
                        f"γ = {fitted_mortality(summary):.4f} per year (mean age of the fit {1 / fitted_mortality(summary):.1f} years).",
                        class_="small mb-2")

        @reactive.effect
        async def draw_age_plot():
            summary = age_summary()
            figure_key = input.age_figure()
            plot = "age_heterogeneity_plot" if figure_key == "age_heterogeneity" else "age_plot"
            if summary is None:
                await send_figure(session, plot, message_figure("Press Apply setup to get the age structure."))
                return
            draw = {"age_fit": age_fit_figure, "age_cumulative": age_cumulative_figure, "age_sexes": age_sex_figure,
                    "age_heterogeneity": age_heterogeneity_figure}[figure_key]
            await send_figure(session, plot, draw(summary, describe(summary)))

        @render.ui
        def fitted_mortality_button():
            summary = age_summary()
            if summary is None:
                return None
            return ui.input_action_button(
                "use_fitted_mortality", f"Use the fitted mortality: {fitted_mortality(summary):.4f} per year ({describe(summary)})",
                class_="btn-sm btn-outline-primary mb-3",
            )

        @reactive.effect
        @reactive.event(input.use_fitted_mortality)
        def use_fitted_mortality():
            summary = age_summary()
            if summary is None:
                return
            gamma = round(fitted_mortality(summary), 4)
            spec = shown_parameters()["mu"]
            # A fit outside the range of the slider widens it
            ui.update_slider("param_mu", value=gamma, min=min(spec["min"], gamma), max=max(spec["max"], gamma))

        @reactive.calc
        def driving_span():
            """(first, last) day, as ISO dates, of the rainfall file in the box of the Setup tab; None if it has no days."""
            try:
                days = driving_days(typed_path(input.setup_rain_file()))
            except (OSError, ValueError, RuntimeError):
                return None
            return None if days is None or not len(days) else (str(days[0]), str(days[-1]))

        @reactive.effect
        def fit_period_to_driving():
            """The period of a new rainfall file starts as all of its days; that of the applied setup is kept."""
            span = driving_span()
            if span is None:
                return
            start, end = span
            with reactive.isolate():
                config = setup()
                if config.period is not None and str(typed_path(input.setup_rain_file())) == config.inputs["rain_file"]:
                    if span[0] <= config.period["start"] and config.period["end"] <= span[1]:
                        start, end = config.period["start"], config.period["end"]
            ui.update_date("setup_start", value=start, min=span[0], max=span[1])
            ui.update_date("setup_end", value=end, min=span[0], max=span[1])

        @reactive.effect
        @reactive.event(input.setup_period_reset)
        def reset_period():
            """Back to the default period: all the days of the rainfall file in the box."""
            span = driving_span()
            if span is None:
                ui.notification_show("The days of the rainfall file cannot be read.", type="warning")
                return
            ui.update_date("setup_start", value=span[0])
            ui.update_date("setup_end", value=span[1])

        def typed_growth():
            """The annual growth factor in the boxes of the Setup tab: 1 + % / 100, or 0 if off or not a number."""
            value = input.setup_growth_percent() if input.setup_growth() else None
            return round(1 + float(value) / 100, 8) if isinstance(value, (int, float)) else 0

        growth_fit = reactive.value(None)  # The last fit to a population series: its result, or what went wrong

        @reactive.effect
        @reactive.event(input.setup_growth_fit)
        def fit_growth_to_series():
            typed = typed_days()
            path = typed_path(input.setup_growth_file()) if input.setup_growth_file().strip() else None
            if path is None or typed is None or typed[2]:
                growth_fit.set({"problem": "Choose a population series, and a valid period above." if path is None else
                                "The period above is not valid yet."})
                return
            try:
                found = fit_growth(read_population(path), typed[0], typed[1])
            except GrowthError as error:
                growth_fit.set({"problem": str(error)})
                return
            growth_fit.set({**found, "path": str(path), "period": (typed[0], typed[1])})
            ui.update_numeric("setup_growth_percent", value=round(100 * (found["g"] - 1), 4))

        @render.ui
        def setup_growth_note():
            fitted = growth_fit()
            if fitted is not None and "problem" in fitted:
                return ui.p(fitted["problem"], class_="small text-danger mb-1")
            growth, typed = typed_growth(), typed_days()
            if not growth or typed is None or typed[2]:
                return None
            over, need = growth_over(growth, typed[0], typed[1]), ceiling_needed(growth, typed[0], typed[1])
            lines = [f"{percent(growth)}: ×{over:.3f} over the period ({typed[0]} to {typed[1]}). growth_ratio_ceiling "
                     f"(Parameters, Demography) must then be {need:g} or more, for the agents born."]
            if fitted is not None and fitted.get("period") == (typed[0], typed[1]):
                lines.append(f"Fitted to {os.path.basename(fitted['path'])}, {fitted['first']:%Y-%m} to {fitted['last']:%Y-%m}: "
                             f"{percent(fitted['g'])}, the values within {100 * fitted['departure']:.1f}% of the line"
                             + ("" if fitted["covers"] else "; the series does not cover the whole period") + ".")
                grid_ = typed_region_grid()[1]
                if grid_ is not None and grid_.get("people"):
                    people, start = grid_["people"], fitted["start"]
                    gap = people / start - 1
                    lines.append(f"The population file gives {people:,.0f} people; the series {start:,.0f} at "
                                 f"{fitted['first']:%Y-%m}" + (f" ({100 * gap:+.0f}%): set the file to the population of the "
                                 "start of the period, which the growth starts from." if abs(gap) > 0.02 else "."))
            return ui.div(*[ui.p(line, class_="small text-muted mb-1") for line in lines])

        @reactive.calc
        def typed_days():
            """(start, end, problem) as dates, of the period in the boxes of the Setup tab; None without driving days."""
            span = driving_span()
            if span is None:
                return None
            first, last = (parse_day(day) for day in span)
            start, end = parse_day(input.setup_start()) or first, parse_day(input.setup_end()) or last
            problem = None
            if end < start:
                problem = "the end is before the start."
            elif start < first or end > last:
                problem = f"the days must be within the driving data, {first} to {last}."
            return start, end, problem

        @render.ui
        def period_summary():
            typed = typed_days()
            if typed is None:
                return ui.p("The days of the rainfall file cannot be read: all of it is simulated.", class_="small text-muted mb-3")
            start, end, problem = typed
            if problem:
                return ui.p(problem.capitalize(), class_="small text-danger mb-3")
            days = (end - start).days + 1
            spin_up = spin_up_problem(int(input.setup_spin_up()), days)
            total = ui.p(ui.tags.strong("Total simulation time: "), length_text(days), class_="small " + ("mb-1" if spin_up else "mb-3"))
            return ui.TagList(total, ui.p(spin_up.capitalize(), class_="small text-danger mb-3")) if spin_up else total

        @render.ui
        def example_note():
            example = setup().mobile.joinpath(*EXAMPLE_FOLDER)
            typed = [input[f"setup_{key}"]().strip() for key, _, kind in REQUIRED_FILES if kind == "netcdf"]
            if any(value and typed_path(value).is_relative_to(example) for value in typed):
                return example_note_box()
            return None

        @reactive.calc
        def typed_shapes_file():
            """(path, Shapes, problem) of the shapefile in its box, before Apply; (None, None, None) without one."""
            value = input.setup_shapes_file()
            if not value or not value.strip():
                return None, None, None
            path = typed_path(value)
            try:
                return path, read_shapes(path), None
            except (ShapeError, OSError) as error:
                return path, None, str(error)

        @render.ui
        def setup_shapes_fields():
            path, shapes, problem = typed_shapes_file()
            if problem is not None:
                return ui.p(f"Shapefile: {problem}.", class_="small text-danger")
            if shapes is None:
                return None
            # The fields chosen for this file in the setup, else a guess at the field that names the areas
            chosen = setup().shapes if setup().shapes and setup().shapes["file"] == str(path) else {}
            fields = {field: field for field in shapes.fields}
            return ui.div(
                ui.layout_columns(
                    ui.input_select("setup_shapes_name", "Areas named by", fields,
                                    selected=chosen.get("name") or name_field(shapes)),
                    ui.input_select("setup_shapes_merge", with_tip(
                        "Merged by", "Areas with the same value of this field are drawn as one, named by it: e.g. "
                                     "villages merged into their districts."),
                                    {"": "Not merged", **fields}, selected=chosen.get("merge") or ""),
                    col_widths=(6, 6),
                ),
                ui.p(f"{len(shapes.geometries):,} areas, in {shapes.crs}"
                     + (", converted to longitude and latitude" if shapes.converted else "")
                     + ". Drawn on the region map now, and on the results map after Apply.",
                     class_="small text-muted mb-1"),
                ui.p(shapes.note, class_="small text-warning-emphasis mb-1") if shapes.note else None,
                class_="mb-3",
            )

        def typed_shapes():
            """The shapes of the boxes of the Setup tab, {file, name, merge}; None without a shapefile."""
            path, shapes, _ = typed_shapes_file()
            if path is None:
                return None
            name = input.setup_shapes_name() if "setup_shapes_name" in input else None
            merge = input.setup_shapes_merge() if "setup_shapes_merge" in input else None
            return {"file": str(path), "name": name or (name_field(shapes) if shapes else None), "merge": merge or None}

        def drawn_shapes(choice):
            """The outlines of the areas of a setup's shapes, for the maps; None without, or if they cannot be drawn."""
            if not choice:
                return None
            try:
                return outlines(areas(read_shapes(choice["file"]), choice.get("name"), choice.get("merge")))
            except (ShapeError, OSError):
                return None

        @reactive.calc
        def typed_drawn():
            return drawn_shapes(typed_shapes())

        def shown_shapes(switch):
            """The outlines of the shapefile in its box on a map of the Setup tab, if its switch is on."""
            return typed_drawn() if switch in input and input[switch]() else None

        def region_shapes():
            return shown_shapes("region_shapes")

        @reactive.calc
        def applied_drawn():
            return drawn_shapes(setup().shapes)

        def typed_region():
            """The region in the boxes of the Setup tab, before Apply."""
            return region_from_fields(input.setup_region(), *[input[f"setup_{key}"]() for key in ("north", "west", "south", "east")],
                                      input.setup_point_lat(), input.setup_point_lon())

        @reactive.calc
        def typed_region_grid():
            """(region, its grid, what is wrong with it) as in the boxes of the Setup tab."""
            region = typed_region()
            problems = region_problems(region)
            if problems:
                return region, None, problems[0].removeprefix("region: ").capitalize() + "."
            try:
                region_grid = read_grid(typed_path(input.setup_pop_file()), region, typed_path(input.setup_rain_file()),
                                        typed_path(input.setup_temp_file()))
            except CellSizeError as error:
                return region, None, str(error)
            except (OSError, ValueError, KeyError, StopIteration, RuntimeError):
                return region, None, "The population, rainfall or temperature file cannot be read."
            if region_grid is None:
                return region, None, "It is outside the grid of the population file."
            if not region_grid["populated"]:
                return region, region_grid, "It has no populated cell."
            return region, region_grid, None

        def degrees(value, positive, negative):
            return f"{abs(value):.3f}°{positive if value >= 0 else negative}"

        @render.ui
        def region_summary():
            region, region_grid, problem = typed_region_grid()
            if problem:
                return ui.p(problem, class_="small text-danger mb-0")
            rows, columns = region_grid["mask"].shape
            people = f"{region_grid['people']:,.0f} people"
            if region_mode(region) == "point":
                place = f"The cell at {degrees(region_grid['lat'][0], 'N', 'S')}, {degrees(region_grid['lon'][0], 'E', 'W')}"
                text = f": {people}."
            else:
                place = "Whole grid" if region is None else "Subregion"
                text = f": {columns} × {rows} cells, {region_grid['simulated']:,} of them simulated, {people}."
            applied = region == setup().region
            return ui.div(
                ui.p(ui.tags.strong(place), text, class_="small mb-1"),
                None if applied else ui.p("Not applied yet: press Apply setup.", class_="small text-warning-emphasis mb-0"),
            )

        def region_outline():
            """The edges of the cells of the region in the boxes, for the region map; None for the whole grid."""
            region, region_grid, _ = typed_region_grid()
            if region is None or region_grid is None:
                return None
            lon, lat = region_grid["full"]
            half_lon = abs(lon[1] - lon[0]) / 2 if len(lon) > 1 else 0.025
            half_lat = abs(lat[1] - lat[0]) / 2 if len(lat) > 1 else 0.025
            return (float(min(region_grid["lon"])) - half_lon, float(max(region_grid["lon"])) + half_lon,
                    float(min(region_grid["lat"])) - half_lat, float(max(region_grid["lat"])) + half_lat)

        regions_drawn = reactive.value(0)

        @reactive.effect
        @reactive.event(input.region_drawn)
        def region_drawn():
            regions_drawn.set(regions_drawn() + 1)
            box = input.region_drawn()
            values = {"north": max(box["y0"], box["y1"]), "west": min(box["x0"], box["x1"]),
                      "south": min(box["y0"], box["y1"]), "east": max(box["x0"], box["x1"])}
            for key, _ in REGION_BOXES:
                ui.update_numeric(f"setup_{key}", value=round(values[key], 3))
            ui.update_radio_buttons("setup_region", selected="box")

        @reactive.effect
        @reactive.event(input.region_click)
        def pick_point():
            if input.setup_region() == "point":
                cell = input.region_click()
                ui.update_numeric("setup_point_lat", value=round(cell["lat"], 3))
                ui.update_numeric("setup_point_lon", value=round(cell["lon"], 3))

        @reactive.calc
        def region_map_data():
            """The population density in the box of the Setup tab, on which the region is chosen; None if unreadable."""
            try:
                return open_field(typed_path(input.setup_pop_file()), "pop_file")
            except (OSError, ValueError, KeyError, StopIteration, TypeError, RuntimeError):
                return None

        def region_map_extent():
            data = region_map_data()
            return None if data is None else extent_key(data["lon"].values, data["lat"].values)

        region_basemap_for = reactive.value(None)

        @reactive.extended_task
        async def region_basemap_task(lon, lat):
            return await asyncio.to_thread(load_basemap, lon, lat)

        @reactive.effect
        def fetch_region_basemap():
            key = region_map_extent()
            if key is None:
                return
            with reactive.isolate():
                if region_basemap_for() == key:
                    return
                region_basemap_for.set(key)
                data = region_map_data()
                region_basemap_task.invoke(data["lon"].values, data["lat"].values)

        def region_basemap():
            ready = region_basemap_task.status() == "success" and region_basemap_for() == region_map_extent()
            return region_basemap_task.result() if ready else None

        region_climates = {}  # Mean rainfall or temperature computed in this session: {key: (field, problem)}
        region_climates_added = reactive.value(0)

        def climate_or_problem(wanted):
            path, key, start, end, choice = wanted
            try:
                return wanted, climatology(path, key, start, end, REGION_MONTHS[choice][1]), None
            except (OSError, ValueError, KeyError, StopIteration, TypeError, RuntimeError) as error:
                return wanted, None, str(error)

        @reactive.extended_task
        async def region_climate_task(wanted):
            return await asyncio.to_thread(climate_or_problem, wanted)

        @reactive.calc
        def region_climate_key():
            """(path, file key, start, end, choice of months) of the mean the region map shows; None for population.
            Over the period typed in Run parameters, or all the days of the file if it cannot be used."""
            key = input.region_layer()
            if key == "pop_file":
                return None
            typed = typed_days()
            start, end = (None, None) if typed is None or typed[2] else typed[:2]
            return str(typed_path(input[f"setup_{key}"]())), key, start, end, input.region_month()

        @reactive.effect
        def compute_region_climate():
            wanted = region_climate_key()
            if wanted is not None and wanted not in region_climates:
                region_climate_task.invoke(wanted)  # One at a time: a second waits for the first

        @reactive.effect
        def keep_region_climate():
            if region_climate_task.status() != "success":
                return
            wanted, field, problem = region_climate_task.result()
            region_climates[wanted] = (field, problem)
            with reactive.isolate():
                region_climates_added.set(region_climates_added() + 1)

        def region_climate_title(wanted, field):
            _, key, start, end, choice = wanted
            period = f"{start} to {end}" if start is not None else "all the days of the file"
            when = "" if REGION_MONTHS[choice][1] is None else f" in {REGION_MONTHS[choice][0]}"
            return f"Mean {REGION_LAYERS[key].lower()}{when}, {period} ({field.attrs['days']:,} days)"

        @reactive.effect
        async def draw_region_map():
            """The population, or the mean rainfall or temperature, and the region in the boxes. What a drag or a click does depends on the choice:
            nothing for the whole grid, a rectangle for a subregion, a cell for a point."""
            regions_drawn()  # A rectangle drawn is replaced by the region it gives
            data = region_map_data()
            if data is None:
                await send_figure(session, "region_map", message_figure("Choose a population density file in Driving files to see the grid."))
                return
            mode = input.setup_region()
            region, region_grid, _ = typed_region_grid()
            wanted = region_climate_key()
            if wanted is None:
                title = "Population density"
                figure = map_figure(data, None, (title, data.attrs.get("units", "")), 1, field_limits(data, log=True),
                                    (), region_basemap(), colour_map="Reds", log=True, shapes=region_shapes())
            else:
                region_climates_added()
                name = REGION_LAYERS[wanted[1]].lower()
                if wanted not in region_climates:
                    await send_figure(session, "region_map", message_figure(f"Computing the mean {name}…"))
                    return
                field, problem = region_climates[wanted]
                if problem is not None:
                    await send_figure(session, "region_map", message_figure(f"The mean {name} cannot be computed: {problem}."))
                    return
                title = region_climate_title(wanted, field)
                figure = map_figure(field, None, (title, field.attrs.get("units", "")), 1, field_limits(field),
                                    (), region_basemap(), colour_map=PREVIEW_STYLE[wanted[1]][0], shapes=region_shapes())
            outline = region_outline()
            if outline is not None:
                west, east, south, north = outline
                figure.add_shape(type="rect", name="region", x0=west, x1=east, y0=south, y1=north, layer="above",
                                 line={"color": BOX, "width": 2.5}, fillcolor="rgba(255, 255, 255, 0.15)")
            if mode == "point" and region_grid is not None:
                figure.add_trace(go.Scatter(x=[region_grid["lon"][0]], y=[region_grid["lat"][0]], mode="markers", hoverinfo="skip",
                                            marker={"symbol": "circle-open", "size": 18, "line": {"width": 3}, "color": BOX},
                                            showlegend=False))
            figure.update_layout(
                title=f"{title}<br><span style='font-size: 0.85em'>{REGION_MAP_TITLES[mode]}</span>",
                margin={"t": 66},  # Two lines of title
                dragmode="drawrect" if mode == "box" else "zoom",
                newshape={"line": {"color": BOX, "width": 2, "dash": "dot"}},
                # The zoom is kept while the grid and the shapefile are the same
                uirevision=str((region_map_extent(), region_shapes() is not None and typed_shapes())),
            )
            # The colour bar just right of the map, which keeps its shape and so does not fill the plot
            figure.layout.meta = {**(figure.layout.meta or {}), "colourBarBeside": True}
            await send_figure(session, "region_map", figure)

        @render.ui
        def setup_status():
            problems = setup_problem()
            if not problems:
                return None
            return ui.div(
                ui.p("Not applied:", class_="mb-1 fw-semibold"),
                ui.tags.ul(*[ui.tags.li(problem) for problem in problems], class_="ps-3 mb-0"),
                class_="small text-danger mt-2",
            )

        def open_browser(field, kind):
            # The browser opens in the folder the GUI was started in (from which typed relative paths are read too;
            # the GUI never changes it)
            browse.set({"field": field, "kind": kind, "folder": Path.cwd()})
            footer = [ui.modal_button("Cancel")]
            if kind == "folder":
                footer.insert(0, ui.input_action_button("browser_use_folder", "Use this folder", class_="btn-primary"))
            body = [ui.output_ui("browser")]
            if kind == "folder":
                body.append(ui.div(
                    ui.input_text("browser_new_name", "New folder in the folder shown", placeholder="e.g. kenya_2025", width="100%"),
                    ui.input_action_button("browser_new_folder", "Create and open", class_="mb-3"),
                    class_="d-flex gap-2 align-items-end border-top pt-3",
                ))
            ui.modal_show(ui.modal(*body, title="Choose a folder" if kind == "folder" else "Choose a file",
                                   footer=ui.TagList(*footer), size="l", easy_close=True))

        def browse_button(field, kind):
            @reactive.effect
            @reactive.event(input[f"browse_{field}"], ignore_init=True)
            def _():
                open_browser(field, kind)

        browse_button("setup_runs_dir", "folder")
        browse_button("cal_data_file", "data")
        browse_button("cal_model_folder", "folder")
        browse_button("setup_shapes_file", "shape")
        browse_button("setup_growth_file", "text")
        calibration = calibration_server(input, output, session, setup, setup_state)
        calibrating = calibration_run_server(
            input, output, session, setup, calibration.objectives, applied_overrides, applied_output, not_applied, load_template,
            lambda: run_task.status() == "running" or analysis.running(), lambda: agents(), lambda: 1.0 if setup().ecology else input.ha(), slider_setup,
            calibration.views, calibration.extra_windows, calibration.span,
        )
        progress_server(input, calibration.prepared, calibrating.what, calibrating.stored, calibration.activity,
                        lambda: input.cal_previous())
        for key, _, kind in (*REQUIRED_FILES, *OPTIONAL_FILES):
            browse_button(f"setup_{key}", kind)

        @render.ui
        def browser():
            state_ = browse()
            if state_ is None:
                return None
            folder = state_["folder"]
            folders, files = list_folder(folder, state_["kind"])

            def entry(name, is_folder):
                return ui.tags.li(ui.tags.a(("📁 " if is_folder else "") + name, href="#", class_="browse-entry",
                                            **{"data-name": name, "data-folder": "1" if is_folder else "0"}))

            items = [entry("..", True)] if folder.parent != folder else []
            items += [entry(name, True) for name in folders] + [entry(name, False) for name in files]
            note = "" if state_["kind"] == "folder" else f"Showing {', '.join(SUFFIX_NAMES[state_['kind']])} files."
            return ui.div(
                ui.p(ui.tags.code(str(folder)), class_="mb-1"),
                ui.p(note, class_="small text-muted mb-2") if note else None,
                ui.tags.ul(*items, class_="list-unstyled", style="max-height: 50vh; overflow-y: auto;"),
            )

        @reactive.effect
        @reactive.event(input.browser_pick)
        def browser_pick():
            state_ = browse()
            pick = input.browser_pick()
            if state_ is None:
                return
            if pick["folder"]:
                folder = state_["folder"].parent if pick["name"] == ".." else state_["folder"] / pick["name"]
                browse.set({**state_, "folder": folder.resolve()})
                return
            ui.update_text(state_["field"], value=str(state_["folder"] / pick["name"]))
            ui.modal_remove()

        @reactive.effect
        @reactive.event(input.browser_new_folder)
        def browser_new_folder():
            state_ = browse()
            if state_ is None or state_["kind"] != "folder":
                return
            path, problem = create_folder(state_["folder"], input.browser_new_name())
            if problem:
                ui.notification_show(problem, type="error")
                return
            browse.set({**state_, "folder": path})
            ui.update_text("browser_new_name", value="")

        @reactive.effect
        @reactive.event(input.browser_use_folder)
        def browser_use_folder():
            state_ = browse()
            if state_ is not None:
                ui.update_text(state_["field"], value=str(state_["folder"]))
                ui.modal_remove()

        def ha_for(nagent):
            """HA, to 8 significant digits, that gives this number of agents."""
            return float(f"{grid()['people'] / nagent:.8g}")

        @reactive.calc
        def agents():
            """The number of agents for the HA set: the people of the simulated region over HA."""
            ha = input.ha()
            if not ha or ha <= 0:
                # No agents in a vector-ecology-only run, and HA is hidden: the number passed is the setup's
                return setup().run["nagent"] if setup().ecology else None
            return max(round(grid()["people"] / ha), 1)

        # HA starts from the number of agents of the setup. After that it is the entry, and the number of
        # agents follows it, also when the region changes.
        started = reactive.value(False)

        @reactive.effect
        def initial_ha():
            grid()
            with reactive.isolate():
                if not started():
                    started.set(True)
                    ui.update_numeric("ha", value=ha_for(config.run["nagent"]))

        @render.ui
        def humans_per_agent():
            nagent = agents()
            if nagent is None:
                return None
            people = grid()["people"]
            text = f"{people:,.0f} people in the simulated region, {nagent:,} agents"
            # Far from 1, as after choosing a small region
            if not HUMANS_PER_AGENT_RANGE[0] <= people / nagent <= HUMANS_PER_AGENT_RANGE[1]:
                text += f". HA = 1 would be {max(round(people), 1):,} agents."
            if input.ha() < 1:
                return ui.TagList(text, ui.div(HA_BELOW_ONE, class_="text-danger"))
            if nagent < FEW_AGENTS and input.ha() > 1:
                # E.g. an HA left from an earlier setup: the run would still go, but not unnoticed
                return ui.TagList(text, ui.div(
                    f"Only {nagent:,} agents (HA {input.ha():,.8g}): results will be very noisy, or meaningless. "
                    f"Lower HA for more agents.", class_="text-warning-emphasis"))
            return text

        @render.ui
        def status():
            task = run_task.status()
            if task == "running":
                reactive.invalidate_later(0.5)
                message, fraction, member, members = state.snapshot()
                prefix = f"Seed {member} of {members}. " if members > 1 else ""
                if fraction is None:
                    bar = ui.div(class_="progress-bar progress-bar-striped progress-bar-animated", style="width: 100%;")
                else:
                    bar = ui.div(class_="progress-bar", style=f"width: {fraction * 100:.0f}%;")
                return ui.card(ui.p(prefix + message, class_="mb-1"), ui.div(bar, class_="progress"))
            if task == "error":
                return ui.card(ui.p("The app failed while running or reading the results. The terminal you started the GUI from shows why."), class_="border-danger")
            outcome = current()
            if outcome is None or outcome.status == "finished":
                return None
            if outcome.status == "cancelled":
                return ui.p("Run cancelled.", class_="mb-0")
            return ui.card(ui.p("The run failed. End of its log:"), ui.tags.pre(outcome.log), class_="border-danger")

        @render.ui
        def run_summary():
            """What the Results tab shows: guidance before the first results, then which run they are from."""
            outcome = current()
            if outcome is None:
                return None if run_task.status() == "running" else no_run_yet()
            if outcome.status != "finished":
                return None
            changed = ", ".join(f"{k}={v:.4g}" for k, v in outcome.overrides.items()) or "none"
            seeds = f"seed {outcome.seeds[0]}" if len(outcome.seeds) == 1 else f"seeds {outcome.seeds[0]} to {outcome.seeds[-1]}"
            return ui.p(
                f"{'Loaded' if outcome.loaded else 'Showing'}: {outcome.nagent:,} agents, {seeds}, changed parameters: {changed}. "
                f"Folder: {outcome.run_dir}",
                class_="small mb-2",
            )

        @render.ui
        def run_plan():
            """What the next run uses (tab 3. Run): the setup applied, HA and the seed, and the parameters and outputs applied."""
            config_ = setup()
            ecology = config_.ecology
            notes = []
            if not_applied():
                notes.append(ui.p(not_applied(), class_="small text-danger mb-2"))
            if setup_state()[0] != "applied":
                notes.append(ui.p("Tab 1. Setup has changes not applied: the run uses the setup below, the one applied last.",
                                  class_="small text-warning-emphasis mb-2"))
            period = period_values(config_)
            if period is None:
                when = "all the days of the rainfall file"
            else:
                start, end = parse_day(period[2]), parse_day(period[3])
                when = f"{period[2]} to {period[3]}, {length_text((end - start).days + 1)}"
            when += ", with spin-up" if config_.run["spin_up"] == 1 else ", without spin-up"
            mode = region_mode(config_.region)
            place = {"point": "One cell", "box": "Subregion"}.get(mode, "Whole grid")
            cells = grid().get("simulated")
            people = grid().get("people")
            where = place + (f": {cells:,} cell{'s' * (cells != 1)} simulated" if cells is not None else "")
            where += f", {people:,.0f} people" if people is not None and not ecology else ""
            seed, n_seeds = input.seed(), input.n_seeds() if input.seed_band() else 1
            seeds = (f"seed {seed}" if n_seeds == 1 else f"seeds {seed} to {seed + n_seeds - 1} (seed band)") if isinstance(seed, int) \
                else "no seed set"
            nagent = agents()
            if ecology:
                who = f"No agents (vector ecology only); {seeds}"
            elif nagent is None:
                who = f"HA not set; {seeds}"
            else:
                who = f"{nagent:,} agents (HA {input.ha():,.8g}); {seeds}"
            files = [ui.tags.span(Path(config_.inputs[key]).name, title=str(config_.inputs[key]))
                     for key in ("rain_file", "temp_file", "pop_file") if config_.inputs.get(key)]
            moved = applied_overrides()
            changed = ", ".join(f"{name} = {value:.4g}" for name, value in moved.items()) or "none: all at their defaults"
            written = ", ".join(output_label(flag) for flag in applied_output()) or "none"

            def row(name, *value):
                return ui.tags.tr(ui.tags.th(name, class_="fw-normal text-muted pe-3", style="white-space: nowrap;"), ui.tags.td(*value))

            return ui.TagList(
                *notes,
                ui.tags.table(
                    ui.tags.tbody(
                        ui.tags.tr(ui.tags.td(ui.tags.strong("Setup (tab 1)"), colspan="2", class_="pt-0")),
                        row("Model", model_said(config_.run)),
                        row("Period", when),
                        row("Region", where),
                        row("Agents and seed", who),
                        row("Threads", str(config_.run["threads"])),
                        row("Driving files", *[item for file in files for item in (file, ui.tags.br())][:-1]),
                        row("Results folder", str(config_.runs_dir)),
                        ui.tags.tr(ui.tags.td(ui.tags.strong("Parameters & outputs (tab 2)"), colspan="2", class_="pt-3")),
                        row("Parameters changed", changed),
                        row("Outputs", f"{written} (and rainfall and temperature)"),
                    ),
                    class_="table table-sm table-borderless small mb-0",
                ),
            )

        @render.ui
        def seed_choice():
            outcome = current()
            if outcome is None or len(outcome.seeds) < 2:
                return None
            return ui.input_select("map_seed", "Seed", {str(i): str(seed) for i, seed in enumerate(outcome.seeds)})

        def shown_member(outcome):
            """Index of the seed on the map and in the upper plot."""
            if len(outcome.seeds) < 2:
                return 0
            index = int(input.map_seed()) if "map_seed" in input and input.map_seed() else 0
            return min(index, len(outcome.seeds) - 1)

        def shown_entry(outcome):
            """The menu is updated after the outcome, so it can briefly name a variable this run does not have."""
            return preferred_variable(outcome.variables, input.variable())

        def shown_variable(outcome):
            age = input.age_group() if "age_group" in input else None
            return resolve_variable(outcome.variables, shown_entry(outcome), age)

        @render.ui
        def age_choice():
            outcome = current()
            if outcome is None or not outcome.seeds or not shown_entry(outcome).startswith(AGE_KEY):
                return None
            ages = age_groups(outcome.variables)[shown_entry(outcome)[len(AGE_KEY):]]
            with reactive.isolate():
                previous = input.age_group() if "age_group" in input else None
            selected = previous if previous in ages else next(iter(age_choices(ages)))
            return ui.input_select("age_group", "Age group", age_choices(ages), selected=selected)

        @reactive.calc
        def colour_limits():
            """Automatic colour range, fixed over the run, the seeds, and the ages of a variable by age,
            so that colours can be compared. On a log scale, from the positive values only."""
            outcome = current()
            entry, log = shown_entry(outcome), input.scale() == "log"
            key = (entry, log)
            if key not in outcome.colour_limits:
                names = age_groups(outcome.variables)[entry[len(AGE_KEY):]].values() if entry.startswith(AGE_KEY) else [entry]
                lows, highs = [], []
                nonpositive, simulated = 0, 0
                for name in names:
                    for result in outcome.results:
                        data = result.open(name)
                        data = data.where(mask_like(data, grid()))
                        if log:
                            simulated += int(data.notnull().sum())
                            nonpositive += int((data <= 0).sum())
                            data = data.where(data > 0)
                        if bool(data.notnull().any()):
                            lows.append(float(data.quantile(0.01, skipna=True)))
                            highs.append(float(data.quantile(0.99, skipna=True)))
                if not highs:
                    limits = (0.001, 1.0) if log else (0.0, 1.0)
                else:
                    lowest = min(lows) if log else min(min(lows), 0.0)
                    highest = max(highs)
                    limits = (lowest, highest if highest > lowest else lowest * 10 if log else lowest + 1.0)
                outcome.colour_limits[key] = limits
                if log:
                    outcome.nonpositive[entry] = nonpositive / simulated if simulated else 0.0
            return outcome.colour_limits[key]

        def colour_key(outcome):
            return shown_entry(outcome), input.scale()

        def shown_limits():
            outcome = current()
            return range_overrides().get(colour_key(outcome)) or colour_limits()

        @reactive.effect
        def show_range():
            """The range in use, in the Minimum and Maximum boxes."""
            outcome = current()
            if outcome is None or not outcome.seeds:
                return
            lowest, highest = shown_limits()
            ui.update_numeric("vmin", value=sig(lowest))
            ui.update_numeric("vmax", value=sig(highest))

        @reactive.effect
        @reactive.event(input.vmin, input.vmax, ignore_init=True)
        def set_range():
            outcome = current()
            lowest, highest = input.vmin(), input.vmax()
            if outcome is None or not outcome.seeds or lowest is None or highest is None:
                return
            with reactive.isolate():
                shown = shown_limits()
                key = colour_key(outcome)
            # The boxes show the range rounded: that is not a change
            if sig(lowest) == sig(shown[0]) and sig(highest) == sig(shown[1]):
                return
            # Kept as typed, as the other box may be changed next to make the pair valid
            if lowest >= highest or (key[1] == "log" and lowest <= 0):
                ui.notification_show(
                    "Not applied: the minimum must be below the maximum, and above 0 on a log scale.", type="warning"
                )
                return
            range_overrides.set({**range_overrides(), key: (float(lowest), float(highest))})

        def warn_nonpositive(outcome):
            """On a log scale, the automatic range leaves out the values at or under 0: say so."""
            if input.scale() != "log":
                return
            lowest = colour_limits()[0]
            share = outcome.nonpositive.get(shown_entry(outcome), 0.0)
            if share > 0:
                ui.notification_show(
                    f"Log scale: the automatic minimum, {sig(lowest)}, is the 1st percentile of the positive values. "
                    f"{share:.1%} of the values are 0 or less and show in the lowest colour, as do those under the minimum.",
                    type="warning",
                )

        @reactive.effect
        @reactive.event(input.auto_range)
        def automatic_range():
            outcome = current()
            if outcome is None or not outcome.seeds:
                return
            overrides = dict(range_overrides())
            overrides.pop(colour_key(outcome), None)
            range_overrides.set(overrides)
            warn_nonpositive(outcome)

        @reactive.effect
        @reactive.event(input.scale, ignore_init=True)
        def switched_scale():
            outcome = current()
            if outcome is None or not outcome.seeds or colour_key(outcome) in range_overrides():
                return
            warn_nonpositive(outcome)

        @reactive.effect
        async def draw_map():
            outcome = current()
            if outcome is None or not outcome.seeds:
                figure = grid_figure(grid(), basemap(), terrain(), applied_drawn())
                # A new shapefile shows its areas; otherwise the zoom is kept
                figure.update_layout(uirevision=f"grid {setup().shapes}")
                await send_figure(session, "map", figure)
                return
            name = shown_variable(outcome)
            data = outcome.fields(name)[shown_member(outcome)]
            day = min(input.day(), outcome.days)
            figure = map_figure(
                data, grid(), outcome.describe(name), day, shown_limits(), selected_cells(), basemap(), terrain(),
                input.colour_map(), input.scale() == "log", shapes=applied_drawn(),
            )
            figure.update_layout(uirevision=f"map {setup().shapes}")
            await send_figure(session, "map", figure)

        @reactive.effect
        @reactive.event(input.cell)
        def select_cell():
            with reactive.isolate():
                cell = input.cell()
                outcome = current()
                if outcome is None or not outcome.seeds:
                    return
                data = outcome.fields(shown_variable(outcome))[shown_member(outcome)]
                # Marked at the centre of the cell whose series is drawn, wherever the click landed
                snapped = snap_to_cell(data["lat"].values, data["lon"].values, cell["lon"], cell["lat"], grid().get("steps") if grid() else None)
                if snapped is not None:
                    selected_cells.set(next_cells(selected_cells(), *snapped))

        @reactive.effect
        async def draw_cell_plot():
            outcome = current()
            cells = selected_cells()
            if outcome is None or not outcome.seeds:
                await send_figure(session, "cell_plot", message_figure("Press Run, then click a cell on the map to see its time series."))
                return
            if not cells:
                await send_figure(session, "cell_plot", message_figure("Click a cell on the map to see its time series, and a second one to compare."))
                return
            name = shown_variable(outcome)
            if outcome.variables[name]["static"]:
                await send_figure(session, "cell_plot", message_figure(STATIC_MESSAGE))
                return
            member = shown_member(outcome)
            data = outcome.fields(name)[member]
            seed = outcome.seeds[member] if len(outcome.seeds) > 1 else None
            await send_figure(session, "cell_plot", cell_figure(data, outcome.describe(name), cells, min(input.day(), outcome.days), seed))

        @reactive.effect
        async def draw_envelope():
            if not input.seed_band():
                return
            outcome = current()
            cells = selected_cells()
            if outcome is None or len(outcome.seeds) < 2:
                await send_figure(session, "envelope_plot", message_figure("Press Run to run the seeds with the same parameters."))
            elif not cells:
                await send_figure(session, "envelope_plot", message_figure("Click a cell on the map to see its range across seeds."))
            elif outcome.variables[shown_variable(outcome)]["static"]:
                await send_figure(session, "envelope_plot", message_figure(STATIC_MESSAGE))
            else:
                name = shown_variable(outcome)
                await send_figure(session, "envelope_plot", envelope_figure(outcome.fields(name), outcome.seeds, outcome.describe(name), cells))

        # Preview of the driving files, in the Setup panel
        preview_cells = reactive.value([])  # The dots on the map: {lon, lat, colour}
        preview_selected = reactive.value(0)  # Index of the dot that a click on the map moves
        preview_adding = reactive.value(False)  # The next click on the map adds a dot
        preview_dots_for = reactive.value(None)  # The grid the dots are on
        preview_ranges = reactive.value({})  # {(path, scale): (minimum, maximum)} set by hand

        @reactive.calc
        def preview_data():
            """(file key, path, what was read, why nothing was) of the file chosen for the preview, as in its box."""
            key = input.preview_file()
            typed = input[f"setup_{key}"]().strip()
            if not typed:
                return key, None, None, f"No {PREVIEW_FILES[key].lower()} file in the box above."
            path = typed_path(typed)
            try:
                data = open_field(path, key)
            except (OSError, ValueError, KeyError, StopIteration, TypeError, RuntimeError) as error:
                return key, path, None, f"Cannot read {path}: {error or type(error).__name__}"
            return key, path, data, None

        def preview_map_data():
            """The field on the preview map, or None for the age structure or a file that cannot be read."""
            key, _, data, problem = preview_data()
            return None if problem or key not in PREVIEW_STYLE else data

        @reactive.effect
        @reactive.event(input.preview_file)
        def preview_style():
            key = input.preview_file()
            if key in PREVIEW_STYLE:
                colour_map, scale = PREVIEW_STYLE[key]
                ui.update_select("preview_colour_map", selected=colour_map)
                ui.update_radio_buttons("preview_scale", selected=scale)

        @reactive.effect
        def preview_days():
            data = preview_map_data()
            if data is not None and "time" in data.dims:
                days = data.sizes["time"]
                with reactive.isolate():
                    ui.update_slider("preview_day", max=max(days, 2), value=min(input.preview_day(), days))

        @reactive.calc
        def preview_auto_limits():
            return field_limits(preview_map_data(), input.preview_scale() == "log")

        def preview_range_key():
            return str(preview_data()[1]), input.preview_scale()

        def preview_limits():
            return preview_ranges().get(preview_range_key()) or preview_auto_limits()

        @reactive.effect
        def show_preview_range():
            if preview_map_data() is None:
                return
            lowest, highest = preview_limits()
            ui.update_numeric("preview_vmin", value=sig(lowest))
            ui.update_numeric("preview_vmax", value=sig(highest))

        @reactive.effect
        @reactive.event(input.preview_vmin, input.preview_vmax, ignore_init=True)
        def set_preview_range():
            lowest, highest = input.preview_vmin(), input.preview_vmax()
            if preview_map_data() is None or lowest is None or highest is None:
                return
            with reactive.isolate():
                shown = preview_limits()
                key = preview_range_key()
            # The boxes show the range rounded: that is not a change
            if sig(lowest) == sig(shown[0]) and sig(highest) == sig(shown[1]):
                return
            if lowest >= highest or (key[1] == "log" and lowest <= 0):
                ui.notification_show("Not applied: the minimum must be below the maximum, and above 0 on a log scale.", type="warning")
                return
            preview_ranges.set({**preview_ranges(), key: (float(lowest), float(highest))})

        @reactive.effect
        @reactive.event(input.preview_auto_range)
        def preview_automatic_range():
            ranges = dict(preview_ranges())
            ranges.pop(preview_range_key(), None)
            preview_ranges.set(ranges)

        preview_basemap_for = reactive.value(None)

        @reactive.extended_task
        async def preview_basemap_task(lon, lat):
            return await asyncio.to_thread(load_basemap, lon, lat)

        def preview_extent():
            data = preview_map_data()
            return None if data is None else extent_key(data["lon"].values, data["lat"].values)

        @reactive.effect
        def fetch_preview_basemap():
            key = preview_extent()
            # The basemap of the Runs map serves a file on the same grid
            if key is None or key == grid_key():
                return
            with reactive.isolate():
                if preview_basemap_for() == key:
                    return
                preview_basemap_for.set(key)
                data = preview_map_data()
                preview_basemap_task.invoke(data["lon"].values, data["lat"].values)

        def preview_basemap():
            key = preview_extent()
            if key == grid_key():
                return basemap()
            ready = preview_basemap_task.status() == "success" and preview_basemap_for() == key
            return preview_basemap_task.result() if ready else None

        def preview_description():
            key, path, data, _ = preview_data()
            return f"{PREVIEW_FILES[key]}: {path.name}", data.attrs.get("units", "")

        @reactive.effect
        async def draw_preview():
            key, path, data, problem = preview_data()
            if problem:
                await send_figure(session, "preview_map", message_figure(problem))
                return
            day = min(input.preview_day(), data.sizes.get("time", 1))
            figure = map_figure(
                data, None, preview_description(), day, preview_limits(), preview_cells(), preview_basemap(),
                colour_map=input.preview_colour_map(), log=input.preview_scale() == "log", selected=preview_selected(),
                shapes=shown_shapes("preview_shapes"),
            )
            # The zoom is kept while the grid and the shapefile shown are the same
            figure.update_layout(meta={"date": figure.layout.meta["date"],
                                       "view": str((preview_extent(), shown_shapes("preview_shapes") is not None and typed_shapes()))})
            await send_figure(session, "preview_map", figure)

        @reactive.effect
        def start_preview_dots():
            """One dot, in the middle of the data, for each grid: the dots are kept while the file changes to another on the same grid."""
            extent = preview_extent()
            if extent is None:
                return
            # The files of a grid can differ in the last digits of their coordinates
            key = tuple(round(value, 3) for value in extent)
            with reactive.isolate():
                if preview_dots_for() == key:
                    return
                preview_dots_for.set(key)
                dot = default_dot(preview_map_data())
                preview_cells.set([dot] if dot else [])
                preview_selected.set(0)
                preview_adding.set(False)

        @reactive.effect
        @reactive.event(input.preview_add)
        def add_preview_dot():
            if preview_map_data() is None:
                return
            if len(preview_cells()) >= MAX_DOTS:
                ui.notification_show(f"At most {MAX_DOTS} dots: remove one to add another.", type="warning")
                return
            preview_adding.set(not preview_adding())

        @reactive.effect
        def show_preview_adding():
            adding = preview_adding()
            ui.update_action_button("preview_add", label="Click a cell on the map…" if adding else "Add dot")

        @reactive.effect
        @reactive.event(input.preview_cell)
        def select_preview_cell():
            with reactive.isolate():
                data = preview_map_data()
                if data is None:
                    return
                cell = input.preview_cell()
                snapped = snap_to_cell(data["lat"].values, data["lon"].values, cell["lon"], cell["lat"], data.attrs.get("cell_steps"))
                if snapped is None:
                    return
                cell = {"lon": snapped[0], "lat": snapped[1]}
                dots = preview_cells()
                if preview_adding() or not dots:
                    added = add_dot(dots, cell["lon"], cell["lat"])
                    preview_cells.set(added)
                    preview_selected.set(len(added) - 1)
                    preview_adding.set(False)
                else:
                    preview_cells.set(move_dot(dots, preview_selected(), cell["lon"], cell["lat"]))

        @reactive.effect
        @reactive.event(input.preview_dot_select)
        def select_preview_dot():
            preview_selected.set(input.preview_dot_select()["index"])

        @reactive.effect
        @reactive.event(input.preview_dot_remove)
        def remove_preview_dot():
            index = input.preview_dot_remove()["index"]
            dots = preview_cells()
            preview_cells.set(remove_dot(dots, index))
            selected = preview_selected()
            preview_selected.set(max(0, selected - 1) if index <= selected else selected)

        @render.ui
        def preview_dots():
            dots, selected = preview_cells(), preview_selected()
            if preview_adding():
                hint = "Click a cell on the map to place the new dot."
            elif not dots:
                hint = "No dots: press Add dot, then click a cell on the map."
            elif len(dots) == 1:
                hint = "Click a cell on the map to move the dot, or press Add dot to compare another cell."
            else:
                hint = "Click a cell on the map to move the highlighted dot. Click a row to highlight another."
            rows = [
                ui.div(
                    ui.span(class_="dot-swatch", style=f"background: {DOT_COLOURS[dot['colour']]};"),
                    ui.span(f"{index + 1}. {dot_label(dot)}"),
                    ui.tags.button("✕", type="button", class_="dot-remove btn btn-sm btn-link text-danger", title="Remove this dot",
                                   **{"data-index": index, "aria-label": f"Remove dot {index + 1}"}),
                    class_="dot-row" + (" selected" if index == selected else ""), tabindex="0", role="button",
                    **{"data-index": index, "aria-pressed": str(index == selected).lower()},
                )
                for index, dot in enumerate(dots)
            ]
            return ui.div(*rows, ui.p(hint, class_="small text-muted mt-1 mb-0"))

        @reactive.effect
        async def draw_preview_cells():
            key, _, _, problem = preview_data()
            data = preview_map_data()
            if key not in DAILY_FILES or problem:
                return
            if "time" not in data.dims:
                await send_figure(session, "preview_cell_plot", message_figure("This file has no days: see the map."))
                return
            if not preview_cells():
                await send_figure(session, "preview_cell_plot", message_figure("Add a dot on the map to see the daily values of its cell."))
                return
            # The line of the day is moved by the browser as the day changes, so the day is not a dependency
            with reactive.isolate():
                day = min(input.preview_day(), data.sizes["time"])
            figure = cell_figure(data, preview_description(), preview_cells(), day, from_zero=key == "rain_file")
            await send_figure(session, "preview_cell_plot", figure)

    return App(app_ui, server, static_assets={"/assets": ASSETS})


HOST = "127.0.0.1"
PORTS_TO_TRY = 20


def free_port(port, host=HOST, tries=PORTS_TO_TRY):
    """The first port from `port` on that nothing is listening on, e.g. another GUI still open."""
    for candidate in range(port, port + tries):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
            try:
                probe.bind((host, candidate))
            except OSError:
                continue
            return candidate
    raise OSError(f"Ports {port} to {port + tries - 1} are all in use: close another GUI, or choose one with --port")


def launch(config, port=8000, browser=True):
    chosen = free_port(port)
    if chosen != port:
        print(f"Port {port} is in use, probably by another GUI: using {chosen}.", flush=True)
    print(f"GUI at http://{HOST}:{chosen}", flush=True)
    run_app(create_app(config), host=HOST, port=chosen, launch_browser=browser)
