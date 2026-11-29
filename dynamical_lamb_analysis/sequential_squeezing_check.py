"""Compare the measured early checkpoint with completed squeezing followed by exchange.

The pump first squeezes an undisplaced thermal mode without coupling to the spin.
The spin starts in its ground state. In the second stage the pump is off and only
number-conserving exchange acts. The bound assumes negligible losses and heating
during exchange. Concurrent pumping and exchange require a different model.
"""
import json
from math import sqrt
from pathlib import Path

INPUTS = Path(__file__).resolve().parent / "inputs"


def bound(thermal_mean, occupation_before_exchange):
    """Return the maximum excited-spin probability, given the non-vacuum weight."""
    vacuum = 1 / sqrt(1 + occupation_before_exchange + thermal_mean * (1 + thermal_mean))
    return 1 - vacuum


def main():
    data = json.loads((INPUTS / "fig2_peak_check.json").read_text())
    spin = data["Pe"]["value"]
    motion = data["n_on"]["value"]
    mean = motion + spin
    excited_max = bound(0.05, mean)
    print(json.dumps({
        "t_ms": data["t_ms"],
        "measured_spin_probability": spin,
        "measured_mean_phonons": motion,
        "initial_thermal_mean": 0.05,
        "inferred_mean_before_exchange": mean,
        "squeezed_thermal_vacuum_probability": 1 - excited_max,
        "upper_spin_probability_after_exchange": excited_max,
        "idle_heating_quanta_in_interval": 20 * data["t_ms"] / 1000,
    }, indent=2))


if __name__ == "__main__":
    main()
