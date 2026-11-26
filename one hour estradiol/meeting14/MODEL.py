"""Meeting 14 experiment: Meeting 13 equations with square-wave SCN.

Time is measured from midnight; integration begins at 07:00. SCN is high from 20:00 to 08:00,
centered at clock hour 2 (02:00); otherwise it equals scn_min.
The sleep multiplier still applies separately from 23:00 to 07:00.
This is the plain Python Euler solver, without the optional compiled helper.
"""

import numpy as np


REFERENCE = {
    "constant_inflow": 6,
    "production_scale": 210.7,
    "activation_midpoint": 1,
    "activation_exponent": 5,
    "inhibition_midpoint": 1,
    "inhibition_exponent": 5,
    "n_gain": 1,
    "n_e2_midpoint": 30.2,
    "e2_feedback_exponent": 2.36,
    "n_period_exponent": 2.36,
    "n_amplitude_exponent": 2.36,
    "n_relaxation": 1,
    "gnrh_pulse_jump": 1,
    "lh_gnrh_gain": 1,
    "period_min": 67.5,
    "period_max": 76.73,
    "scn_min": 35,
    "scn_max": 277,
    "sleep_multiplier": 1.55,
    "scn_phase": 2,
    "gnrh_half_life_min": 4.09,
    "lh_half_life_min": 29,
    "e2_half_life_min": 22.53,
}
KEYS = tuple(REFERENCE)
STEP_H = 1.5 / 3600.
INITIAL_CLOCK_H = 7.
WARMUP_H = 96.
OUTPUT_H = 72.


def simulate_endocrine(
    output_h=OUTPUT_H,
    warmup_h=WARMUP_H,
    step_h=STEP_H,
    constant_inflow=6,
    production_scale=210.7,
    activation_midpoint=1,
    activation_exponent=5,
    inhibition_midpoint=1,
    inhibition_exponent=5,
    n_gain=1,
    n_e2_midpoint=30.2,
    e2_feedback_exponent=2.36,
    n_period_exponent=2.36,
    n_amplitude_exponent=2.36,
    n_relaxation=1,
    gnrh_pulse_jump=1,
    lh_gnrh_gain=1,
    period_min=67.5,
    period_max=76.73,
    scn_min=35,
    scn_max=277,
    sleep_multiplier=1.55,
    scn_phase=2,
    gnrh_half_life_min=4.09,
    lh_half_life_min=29,
    e2_half_life_min=22.53,
):
    """Integrate with independent E2 feedback, pulse-period and amplitude powers.

    E2 feedback also determines initial N. The two N pulse maps use only their
    respective exponents. Setting all three to h reproduces the old shared h.
    M_sleep(t) is sleep_multiplier during 23:00-07:00 and 1 while awake.
    The sleep_indicator output is retained for existing plotting callers.
    """
    feedback_h = e2_feedback_exponent
    period_h = n_period_exponent
    amplitude_h = n_amplitude_exponent
    if any(not np.isfinite(h) or h <= 0 for h in (feedback_h, amplitude_h, period_h)):
        raise ValueError('Central Hill exponents must be finite and positive')
    if not (1 <= activation_exponent <= 8 and 1 <= inhibition_exponent <= 8):
        raise ValueError('LH Hill exponents must be in [1,8]')
    if not 0 < step_h <= min(1., 1./n_relaxation,
        gnrh_half_life_min/(60*np.log(2)),lh_half_life_min/(60*np.log(2)),
        e2_half_life_min/(60*np.log(2))):
        raise ValueError('Euler step cannot preserve all state bounds')
    elapsed_h = np.arange(round((warmup_h + output_h) / step_h) + 1) * step_h
    time_h = elapsed_h + INITIAL_CLOCK_H
    n_state = np.empty(len(time_h))
    gnrh = np.empty(len(time_h))
    lh = np.empty(len(time_h))
    e2 = np.empty(len(time_h))
    phi = np.empty(len(time_h))
    responsiveness=np.empty(len(time_h))
    clock_h = time_h % 24
    sleep=(clock_h>=23)|(clock_h<7)
    m_sleep=np.where(sleep, sleep_multiplier, 1.)
    # High for 12 hours centered on scn_phase: [20, 32) modulo 24 by default.
    # Evaluate on the original elapsed-time grid for identical forcing at the edges.
    elapsed_scn_phase = (scn_phase - INITIAL_CLOCK_H) % 24
    scn = np.where((elapsed_h - elapsed_scn_phase + 6) % 24 < 12, scn_max, scn_min)
    gnrh[0],lh[0],e2[0],phi[0]=0.,3.,19.,0.
    n_state[0]=n_gain*n_e2_midpoint**feedback_h/(n_e2_midpoint**feedback_h+e2[0]**feedback_h)
    responsiveness[0]=inhibition_midpoint**inhibition_exponent/(inhibition_midpoint**inhibition_exponent+lh[0]**inhibition_exponent)
    for i in range(len(time_h)-1):
        phi[i+1]=phi[i]+60.*step_h/(
            (period_max-(period_max-period_min)*n_state[i]**period_h/(1.+n_state[i]**period_h))
            *m_sleep[i])
        n_state[i+1]=n_state[i]+step_h*n_relaxation*(
            n_gain*n_e2_midpoint**feedback_h/(n_e2_midpoint**feedback_h+e2[i]**feedback_h)-n_state[i])
        gnrh[i+1]=gnrh[i]-step_h*(60.*np.log(2.)/gnrh_half_life_min)*gnrh[i]+(
            gnrh_pulse_jump*n_state[i]**amplitude_h/(1.+n_state[i]**amplitude_h)
            *scn[i]
            *(np.floor(phi[i+1])-np.floor(phi[i])))
        lh[i+1]=lh[i]+step_h*(lh_gnrh_gain*gnrh[i]-(60.*np.log(2.)/lh_half_life_min)*lh[i])
        responsiveness[i+1]=responsiveness[i]+step_h*(
            inhibition_midpoint**inhibition_exponent/(inhibition_midpoint**inhibition_exponent+lh[i]**inhibition_exponent)-responsiveness[i])
        e2[i+1]=e2[i]+step_h*(constant_inflow+production_scale
            *lh[i]**activation_exponent/(activation_midpoint**activation_exponent+lh[i]**activation_exponent)
            *responsiveness[i]-(60.*np.log(2.)/e2_half_life_min)*e2[i])
    return dict(time_h=time_h,N=n_state,GnRH=gnrh,LH=lh,E2=e2,phi=phi,
        R=responsiveness,SCN=scn,sleep_indicator=sleep.astype(float))

