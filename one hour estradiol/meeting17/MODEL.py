"""Meeting 17 core temperature driven by estradiol, basal heat, and activity.

The endocrine solver is copied from Meeting 10. This keeps its timing and
E2 waveform intact while removing the direct SCN drive from thermogenesis.
"""

import numpy as np


# Simulation grid.  Six-second steps preserve the Meeting 8 integration scale.
STEP_H = 1.0 / 600.0
ZT_PERIOD_H = 24.0
WARMUP_H = 96.0
OUTPUT_H = 72.0

# Literature-scale kinetic anchors retained from Meeting 8.
GNRH_HALF_LIFE_H = 1.0 / 15.0  # 4 min
LH_HALF_LIFE_H = 1.0 / 3.0  # 20 min
E2_HALF_LIFE_H = 22.0 / 60.0  # 22 min; lower literature-defensible bound
K_GNRH = np.log(2.0) / GNRH_HALF_LIFE_H
K_LH = np.log(2.0) / LH_HALF_LIFE_H
K_E2 = np.log(2.0) / E2_HALF_LIFE_H

# Pulse-period endpoints are held fixed to the literature-scale interval used
# in Meeting 8. The N turnover rate and both N response midpoints are fixed at 1.
PULSE_PERIOD_MIN_MIN = 51.0
PULSE_PERIOD_MAX_MIN = 75.0
HILL_COEFFICIENT = 5.0

# Phenomenological Meeting 9 calibration constants.
N_GAIN = 100.0
N_E2_HALF_PG_ML = 11.0
GNRH_PULSE_MAX_JUMP = 100.0
LH_GNRH_GAIN = 1.0
E2_GAIN = 15.0

# ZT0 is 07:00 in the shared project clock. Licinio et al. kept participants
# in darkness and asleep from 23:00 to 07:00, corresponding to ZT16--ZT24.
# Each row is (start ZT hour, end ZT hour, pulse-period multiplier).
WAKE_PULSE_PERIOD_MULTIPLIER = 1.0
SLEEP_PERIOD_BOUTS_ZT = (
    (16.0, 24.0, 1.57),
)

# First-edition endocrine SCN hypothesis. The smooth reproductive gain ranges
# from 1 to 2 and peaks at 08:00 (ZT1). Licinio fixes 08:00 at one hour after
# lights-on; Kerdelhue supports an early-morning LH-surge gate at 04:00--08:00
# clock time but did not report a ZT reference. This remains an inferred phase,
# not a direct measurement of peak human SCN-to-GnRH signaling.
SCN_ENDOCRINE_MIN_DRIVE = 1.0
SCN_ENDOCRINE_MAX_DRIVE = 2.0
SCN_ENDOCRINE_PEAK_ZT = 1.0


def _increasing_hill(value, half, exponent):
    value_power = value**exponent
    return value_power / (half**exponent + value_power)


def _decreasing_hill(value, half, exponent):
    half_power = half**exponent
    return half_power / (half_power + value**exponent)


def simulate_endocrine(
    output_h=OUTPUT_H,
    warmup_h=WARMUP_H,
    step_h=STEP_H,
    n_gain=N_GAIN,
    n_e2_half_pg_ml=N_E2_HALF_PG_ML,
    gnrh_pulse_max_jump=GNRH_PULSE_MAX_JUMP,
    lh_gnrh_gain=LH_GNRH_GAIN,
    e2_gain=E2_GAIN,
    added_e2=0.0,
):
    """Integrate N, GnRH, LH, and E2 while retaining the pulse counter phi."""

    total_h = warmup_h + output_h
    steps = round(total_h / step_h)
    time_h = np.arange(steps + 1, dtype=float) * step_h
    scn_endocrine_drive = scn_drive(time_h)
    sleep_period_drive = sleep_period_multiplier(time_h)
    n_state = np.empty(steps + 1)
    gnrh = np.empty(steps + 1)
    lh = np.empty(steps + 1)
    e2 = np.empty(steps + 1)
    phi_trace = np.empty(steps + 1)

    gnrh[0], lh[0], e2[0], phi_trace[0] = 0.0, 5.0, 15.0, 0.0
    n_state[0] = n_gain * _decreasing_hill(
        e2[0] + added_e2, n_e2_half_pg_ml, HILL_COEFFICIENT
    )

    phi = 0.0
    for i in range(steps):
        n_value = n_state[i]
        period_activation = _increasing_hill(
            n_value, 1.0, HILL_COEFFICIENT
        )
        waking_period_min = PULSE_PERIOD_MAX_MIN - (
            PULSE_PERIOD_MAX_MIN - PULSE_PERIOD_MIN_MIN
        ) * period_activation
        period_min = waking_period_min * sleep_period_drive[i]

        phi_new = phi + 60.0 * step_h / period_min
        fires = np.floor(phi_new) > np.floor(phi)
        pulse = 0.0
        if fires:
            pulse = (
                gnrh_pulse_max_jump
                * _increasing_hill(
                    n_value,
                    1.0,
                    HILL_COEFFICIENT,
                )
                * scn_endocrine_drive[i]
            )
        phi = phi_new

        n_target = n_gain * _decreasing_hill(
            e2[i] + added_e2, n_e2_half_pg_ml, HILL_COEFFICIENT
        )
        n_state[i + 1] = n_value + step_h * (n_target - n_value)
        gnrh[i + 1] = gnrh[i] + step_h * (-K_GNRH * gnrh[i]) + pulse

        # No direct E2 -> LH inhibition: this is the Meeting 9 model decision.
        lh[i + 1] = lh[i] + step_h * (
            lh_gnrh_gain * gnrh[i] - K_LH * lh[i]
        )
        e2[i + 1] = e2[i] + step_h * (
            e2_gain * lh[i] - K_E2 * e2[i]
        )
        phi_trace[i + 1] = phi

    return {
        "time_h": time_h,
        "SCN_drive": scn_endocrine_drive,
        "sleep_period_multiplier": sleep_period_drive,
        "N": n_state,
        "phi": phi_trace,
        "GnRH": gnrh,
        "LH": lh,
        "E2": e2,
    }


# Thermal measurements and literature-informed scales.
AMBIENT_TEMPERATURE_C = 21.25
INITIAL_TEMPERATURE_C = 37.0

ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G = 22.36
ZENGIN_SHORT_TERM_WT_OVX_FAT_MASS_G = 3.98
ZENGIN_SHORT_TERM_WT_OVX_FAT_FRACTION = (
    ZENGIN_SHORT_TERM_WT_OVX_FAT_MASS_G
    / ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G
)

MOUSE_SPECIFIC_HEAT_CAL_G_C = (
    0.9100 - 0.5231 * ZENGIN_SHORT_TERM_WT_OVX_FAT_FRACTION
)
BODY_HEAT_CAPACITY_KCAL_C = (
    MOUSE_SPECIFIC_HEAT_CAL_G_C
    * ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G
    / 1000.0
)

# The digitized OVX resting-heat estimate is approximately 0.32 kcal/h;
# Meeting 9 now uses that central estimate rather than the former 0.31 lower
# calibration value.
OVX_BACKGROUND_HEAT_KCAL_H = 0.32
OVX_MEAN_RESTING_HEAT_KCAL_H = OVX_BACKGROUND_HEAT_KCAL_H

ABREU_VIEIRA_REFERENCE_BODY_MASS_G = 26.97
ABREU_VIEIRA_REFERENCE_CONDUCTANCE_KCAL_H_C = 0.0255
WHOLE_BODY_CONDUCTANCE_KCAL_H_C = (
    ABREU_VIEIRA_REFERENCE_CONDUCTANCE_KCAL_H_C
    * (
        ZENGIN_SHORT_TERM_WT_OVX_BODY_MASS_G
        / ABREU_VIEIRA_REFERENCE_BODY_MASS_G
    ) ** (2.0 / 3.0)
)

# Keep Meeting 10's thermogenic gain and Hill parameters.
E2_WHOLE_BODY_THERMOGENIC_FRACTION = 0.14
E2_HEAT_HALF_PG_ML = 30.0
E2_HEAT_HILL_COEFFICIENT = 5.0

# Meeting 17 pregnancy comparison. Added E2 is expressed in pg/mL.
PREGNANT_ADDED_E2 = 17.7
PREGNANT_ACTIVITY_MULTIPLIER = 0.30

# Activity remains a separate temperature-equivalent input.
ACTIVITY_TEMPERATURE_DIFFERENCE_C = 1.9
ACTIVITY_BOUTS_ZT = (
    (12.0, 17.0, 1.0),
)

THERMAL_RATE_CONSTANT_H = (
    WHOLE_BODY_CONDUCTANCE_KCAL_H_C / BODY_HEAT_CAPACITY_KCAL_C
)
BASAL_TEMPERATURE_RATE_C_H = (
    OVX_BACKGROUND_HEAT_KCAL_H / BODY_HEAT_CAPACITY_KCAL_C
)
E2_WHOLE_BODY_THERMOGENIC_GAIN_C_H = (
    E2_WHOLE_BODY_THERMOGENIC_FRACTION
    * OVX_BACKGROUND_HEAT_KCAL_H
    / BODY_HEAT_CAPACITY_KCAL_C
)


def zeitgeber_hour(time_h):
    """Map simulation time to the repeating ZT0--ZT24 clock."""

    return np.mod(time_h, ZT_PERIOD_H)


def sleep_period_multiplier(zt_h):
    """Return 1 awake and 1.57 during the Licinio sleep window."""

    phase_h = zeitgeber_hour(zt_h)
    multiplier = np.full_like(
        phase_h,
        WAKE_PULSE_PERIOD_MULTIPLIER,
        dtype=float,
    )

    for start_h, end_h, height in SLEEP_PERIOD_BOUTS_ZT:
        if start_h <= end_h:
            in_bout = (phase_h >= start_h) & (phase_h < end_h)
        else:
            in_bout = (phase_h >= start_h) | (phase_h < end_h)
        multiplier = np.where(in_bout, height, multiplier)

    return multiplier


def scn_drive(zt_h):
    """Return the smooth 1--2 reproductive gain, peaking at ZT1/08:00."""

    midpoint = (SCN_ENDOCRINE_MAX_DRIVE + SCN_ENDOCRINE_MIN_DRIVE) / 2.0
    amplitude = (SCN_ENDOCRINE_MAX_DRIVE - SCN_ENDOCRINE_MIN_DRIVE) / 2.0
    drive = midpoint + amplitude * np.cos(
        2.0
        * np.pi
        * (zeitgeber_hour(zt_h) - SCN_ENDOCRINE_PEAK_ZT)
        / ZT_PERIOD_H
    )

    return drive


def e2_heat_hill(e2_pg_ml):
    """Return the fraction of maximal heat input activated by current E2."""
    return _increasing_hill(e2_pg_ml, E2_HEAT_HALF_PG_ML, E2_HEAT_HILL_COEFFICIENT)


def activity_drive(zt_h):
    """Return the editable piecewise-constant activity schedule."""

    phase_h = zeitgeber_hour(zt_h)
    activity = np.zeros_like(phase_h, dtype=float)

    for start_h, end_h, height in ACTIVITY_BOUTS_ZT:
        if start_h <= end_h:
            in_bout = (phase_h >= start_h) & (phase_h < end_h)
        else:
            in_bout = (phase_h >= start_h) | (phase_h < end_h)
        activity = np.where(in_bout, height, activity)

    return activity


def temperature_rate(temperature_c, e2_pg_ml, activity, activity_multiplier=1.0):
    """Return the rate of core temperature change in degrees Celsius per hour."""
    e2_heat = E2_WHOLE_BODY_THERMOGENIC_GAIN_C_H * e2_heat_hill(e2_pg_ml)
    activity_heat = (
        THERMAL_RATE_CONSTANT_H
        * activity_multiplier
        * ACTIVITY_TEMPERATURE_DIFFERENCE_C
        * activity
    )
    heat_loss = THERMAL_RATE_CONSTANT_H * (temperature_c - AMBIENT_TEMPERATURE_C)
    return BASAL_TEMPERATURE_RATE_C_H + e2_heat + activity_heat - heat_loss


def simulate_temperature(time_h, e2, activity_multiplier=1.0):
    """Integrate core temperature on the endocrine time grid."""
    if len(time_h) != len(e2):
        raise ValueError("time_h and e2 must have the same length")

    temperature = np.empty(len(time_h))
    temperature[0] = INITIAL_TEMPERATURE_C
    activity = activity_drive(time_h)
    for i, step_h in enumerate(np.diff(time_h)):
        temperature[i + 1] = temperature[i] + step_h * temperature_rate(
            temperature[i], e2[i], activity[i], activity_multiplier
        )
    return temperature


def run(output_h=OUTPUT_H, pregnant_activity_multiplier=PREGNANT_ACTIVITY_MULTIPLIER):
    """Return cycling and added-E2 temperature cases after warmup."""
    endocrine = simulate_endocrine(output_h=output_h)
    time_h = endocrine["time_h"]
    cycling_e2 = endocrine["E2"]
    pregnant = simulate_endocrine(output_h=output_h, added_e2=PREGNANT_ADDED_E2)
    pregnant_e2 = pregnant["E2"] + PREGNANT_ADDED_E2
    cycling_temperature = simulate_temperature(time_h, cycling_e2)
    pregnant_temperature = simulate_temperature(
        time_h, pregnant_e2, activity_multiplier=pregnant_activity_multiplier
    )

    retained = slice(round(WARMUP_H / STEP_H), None)
    return {
        "hour": time_h[retained] - WARMUP_H,
        "cycling_e2_pg_ml": cycling_e2[retained],
        "pregnant_e2_pg_ml": pregnant_e2[retained],
        "cycling_temperature_c": cycling_temperature[retained],
        "pregnant_temperature_c": pregnant_temperature[retained],
    }
