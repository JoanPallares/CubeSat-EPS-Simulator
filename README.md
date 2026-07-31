# CubeSat Electrical Power System Simulator

Python simulation of a CubeSat (1U/3U) Electrical Power System: solar array, Li-ion battery, MPPT, power distribution, orbital power budget, and multi-year mission lifetime, every component calibrated against a real datasheet or a published source, not arbitrary numbers.

![Mission lifetime: nominal battery survives 3 years; an undersized one fails unserviced but survives with scheduled maintenance](outputs/mission_lifetime_aging.png)

![5-panel spinning spacecraft: per-face solar power over one orbit](outputs/ship_panel_illumination.png)

Built by Joan Pallarès (Electrical Engineer, MSc Computational & Mathematical Engineering) as a hands-on bridge from systems validation / Systems simulation / EMC into spacecraft power systems engineering. Every module is validated against a real reference, a manufacturer datasheet, a published degradation model, or a standard orbital-mechanics formula, and every simplifying assumption is stated explicitly rather than hidden. For the full write-up methodology, results, conclusions, real-world applications, and references, in English and Japanese, see **[`REPORT.md`](REPORT.md)**.

## Architecture

![Architecture diagram](assets/architecture.svg)

The pipeline: orbital eclipse/sunlit timing drives the solar array, MPPT tracks its maximum power point, the power bus balances generation against battery and loads, and the project's original question a separate long-duration model ages the battery and solar cells over years to see how (and whether) the whole system survives.

## What's inside

| Module | What it does | Key result |
|---|---|---|
| **Solar Array Model** | Single-diode equivalent circuit; parameters fit to a real AzurSpace 3G30A datasheet via nonlinear least-squares (Villalva et al., 2009) | <0.2% error vs. datasheet Isc/Voc/Vmp/Imp |
| **Battery Model** | Li-ion Thevenin equivalent circuit (Panasonic NCR18650B), coulomb-counted SoC, CC-CV charge, constant-power pack discharge | 100% rated capacity delivered at 0.2C/0.5C/1C, correct current taper on charge |
| **MPPT** | Perturb & Observe and Incremental Conductance, benchmarked under stepped irradiance (simulated shadows) | 98.6–99.6% tracking efficiency; a smaller step size performing *worse* under fast irradiance changes is a real, explained trade-off |
| **Power Distribution** | Power bus/PDU: converter-efficiency losses, battery charge/discharge balance, priority-based load shedding (OBC/ADCS/COMMS) | Essential load (OBC) never shed, even in a deliberately stressed low-margin scenario |
| **Orbit Simulation** | Simplified LEO orbit: Kepler orbital period, eclipse fraction from altitude + beta angle (cylindrical shadow model) | Full multi-orbit power budget with battery SoC tracked across consecutive orbits |
| **Mission Lifetime** | Multi-year battery (cycle + calendar) and solar-cell (radiation) aging on a 5-panel spinning spacecraft; unserviced vs. serviced comparison | Well-margined battery: 91.6% health after 3 years. Undersized battery: fails at 2.7 years unserviced, survives at 99.5% health with 2 scheduled replacements |

Each module has a matching `tests/validate_*.py` script that runs it, validates it against a reference value, and generates the plot(s) saved in `outputs/`.

## Notable finding: an integration-level bug

Every module passed its own validation test in isolation, but chaining several orbits together for the Orbit Simulation step exposed a sign-convention bug in the Power Distribution module: the battery's charging current was silently clamped to zero, so it never actually recharged even with a positive average power margin. Single-orbit tests couldn't see it; only a longer, chained simulation could. It's fixed now, but it's a useful reminder that subsystem tests are necessary and not sufficient, full write-up in `REPORT.md`.

## Quick start

```bash
pip install -r requirements.txt

python3 tests/validate_solar_cell.py
python3 tests/validate_battery.py
python3 tests/validate_mppt.py
python3 tests/validate_power_bus.py
python3 tests/validate_orbit_mission.py
python3 tests/validate_long_term_mission.py
```

## Project structure

```
src/            solar_cell.py · battery.py · mppt.py · power_bus.py · orbit.py · aging.py · spacecraft.py
tests/          one validate_*.py per module above
outputs/        generated plots (also included, pre-run)
assets/         architecture diagram
REPORT.md       full technical report (EN/JA): methodology, results, conclusions, references
```

## Requirements

```
numpy
scipy
matplotlib
```

## License

MIT — see [`LICENSE`](LICENSE).
