// Sample the Meeting 13 forward Euler solver at regular intervals in one process.
// Constants come from MODEL.REFERENCE through the Python sweep.
const fs = require('node:fs');

const { reference, pairs, stepSeconds, startHour, sampleSeconds, sampleCount } =
    JSON.parse(fs.readFileSync(0, 'utf8'));
const dt = stepSeconds / 3600;
const first = Math.round(startHour / dt);
const stride = Math.round(sampleSeconds / stepSeconds);
const last = first + (sampleCount - 1) * stride;
const stepsPerDay = Math.round(24 / dt);
const sleepStart = Math.round(16 / dt); // 23:00, sixteen hours after initialization.

const {
    constant_inflow, production_scale, activation_midpoint, activation_exponent,
    inhibition_midpoint, n_gain, n_e2_midpoint, e2_feedback_exponent,
    n_period_exponent, n_relaxation, gnrh_pulse_jump, lh_gnrh_gain,
    period_min, period_max, scn_min, scn_max, sleep_multiplier, scn_phase,
    gnrh_half_life_min, lh_half_life_min, e2_half_life_min,
} = reference;
const e2Mid = Math.pow(n_e2_midpoint, e2_feedback_exponent);
const activationMid = Math.pow(activation_midpoint, activation_exponent);
const gnrhDecay = 60 * Math.log(2) / gnrh_half_life_min;
const lhDecay = 60 * Math.log(2) / lh_half_life_min;
const e2Decay = 60 * Math.log(2) / e2_half_life_min;

function simulate(lhExponent, amplitudeExponent, samples, index) {
    const inhibitionMid = Math.pow(inhibition_midpoint, lhExponent);
    let G = 0, L = 3, E = 19, phase = 0;
    let N = n_gain * e2Mid / (e2Mid + Math.pow(E, e2_feedback_exponent));
    let R = inhibitionMid / (inhibitionMid + Math.pow(L, lhExponent));
    let dayStep = 0;
    let nextSample = first;
    for (let i = 0; i <= last; i++) {
        if (i === nextSample) {
            samples[index++] = E;
            nextSample += stride;
        }
        const sleep = dayStep >= sleepStart ? sleep_multiplier : 1;
        const nPeriod = Math.pow(N, n_period_exponent);
        const period = period_max - (period_max - period_min) * nPeriod / (1 + nPeriod);
        const nextPhase = phase + 60 * dt / (period * sleep);

        let nextG = G - dt * gnrhDecay * G;
        const crossings = Math.floor(nextPhase) - Math.floor(phase);
        if (crossings > 0) {
            const nAmplitude = Math.pow(N, amplitudeExponent);
            const scn = (scn_max + scn_min) / 2 + (scn_max - scn_min) / 2 *
                Math.cos(2 * Math.PI * (dayStep * dt - scn_phase) / 24);
            nextG += gnrh_pulse_jump * nAmplitude / (1 + nAmplitude) * scn * crossings;
        }
        const nextN = N + dt * n_relaxation *
            (n_gain * e2Mid / (e2Mid + Math.pow(E, e2_feedback_exponent)) - N);
        const nextL = L + dt * (lh_gnrh_gain * G - lhDecay * L);
        const lhInhibition = Math.pow(L, lhExponent);
        const nextR = R + dt * (inhibitionMid / (inhibitionMid + lhInhibition) - R);
        const lhActivation = Math.pow(L, activation_exponent);
        E += dt * (constant_inflow + production_scale * lhActivation /
            (activationMid + lhActivation) * R - e2Decay * E);
        N = nextN;
        G = nextG;
        L = nextL;
        R = nextR;
        phase = nextPhase;
        if (++dayStep === stepsPerDay) dayStep = 0;
    }
}

const samples = new Float64Array(pairs.length * sampleCount);
pairs.forEach(([lh, amplitude], index) => simulate(lh, amplitude, samples, index * sampleCount));
const bytes = Buffer.allocUnsafe(8 * samples.length);
samples.forEach((value, i) => bytes.writeDoubleLE(value, 8 * i));
process.stdout.write(bytes);
