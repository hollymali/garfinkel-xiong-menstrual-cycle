"""Build the separate Meeting 13 explorer from the current Meeting 12 sources.

The original chat attachment was not available locally; this is a reconstructed,
checked setup script. Run alongside meeting12, or pass --source and --output.
Existing, different destination files are never overwritten.
"""
import argparse
import ast
import hashlib
import json
from pathlib import Path


EXPONENTS = ("e2_feedback_exponent", "n_period_exponent", "n_amplitude_exponent")


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Source changed: expected exactly one occurrence of {old!r}")
    return text.replace(old, new, 1)


def update_model(text):
    text = replace_once(text,
        "Defaults match meeting12/model.py and the Ultradian Rhythm Parameters baseline.",
        "Meeting 13 splits the central exponent into three independent defaults of 2.36.\n"
        "Other defaults match meeting12/sweep_model.py; its shared exponent is 2.36.")
    text = replace_once(text, '    "central_hill_exponent": 2.36,',
        '\n'.join(f'    "{key}": 2.36,' for key in EXPONENTS))
    text = replace_once(text, "    central_hill_exponent=2.36,",
        '\n'.join(f'    {key}=2.36,' for key in EXPONENTS))
    text = replace_once(text,
        "    e2_feedback_exponent=None,\n    n_amplitude_exponent=None,\n    n_period_exponent=None,\n", "")
    start = text.index('    """Integrate the HPG model with optional independent central exponents.')
    end = text.index('    if any(not np.isfinite(h)', start)
    text = text[:start] + '''    """Integrate with independent E2 feedback, pulse-period and amplitude powers.

    E2 feedback also determines initial N. The two N pulse maps use only their
    respective exponents. Setting all three to h reproduces the old shared h.
    M_sleep(t) is sleep_multiplier during 23:00-07:00 and 1 while awake.
    The sleep_indicator output is retained for existing plotting callers.
    """
    feedback_h = e2_feedback_exponent
    period_h = n_period_exponent
    amplitude_h = n_amplitude_exponent
''' + text[end:]
    start = text.index('    feedback_h = parameters.get("e2_feedback_exponent")')
    end = text.index('    if any(not np.isfinite(h)', start)
    text = text[:start] + '''    parameters = dict(REFERENCE, **parameters)
    unknown = set(parameters) - set(KEYS)
    if unknown:
        raise ValueError("Unknown model parameters: " + ", ".join(sorted(unknown)))
    feedback_h = parameters["e2_feedback_exponent"]
    period_h = parameters["n_period_exponent"]
    amplitude_h = parameters["n_amplitude_exponent"]
''' + text[end:]
    text = replace_once(text,
        '                       *(str(parameters[key]) for key in KEYS), str(feedback_h),\n'
        '                       str(amplitude_h), str(period_h)]',
        '                       *(str(parameters[key]) for key in KEYS)]')
    text = replace_once(text, ' / "meeting11_hpg" / fingerprint', ' / "meeting13_hpg" / fingerprint')
    start = text.index('        double[] p=new double[22];')
    end = text.index('        if(dt>1', start)
    text = text[:start] + '''        if(args.Length != 27) throw new Exception("Expected 23 Meeting 13 parameters");
        double[] p=new double[23];
        for(int k=0;k<p.Length;k++) p[k]=double.Parse(args[k+4],CultureInfo.InvariantCulture);
        double constant_inflow=p[0],production_scale=p[1],activation_midpoint=p[2],activation_exponent=p[3],
            inhibition_midpoint=p[4],inhibition_exponent=p[5],n_gain=p[6],n_e2_midpoint=p[7],
            feedback_h=p[8],period_h=p[9],amplitude_h=p[10],n_relaxation=p[11],
            gnrh_pulse_jump=p[12],lh_gnrh_gain=p[13],period_min=p[14],period_max=p[15],
            scn_min=p[16],scn_max=p[17],sleep_multiplier=p[18],scn_phase=p[19],
            gnrh_half_life_min=p[20],lh_half_life_min=p[21],e2_half_life_min=p[22];
''' + text[end:]
    text = replace_once(text,
        '    sleep=(((time_h+7)%24>=23)|((time_h+7)%24<7)).astype(float)',
        '    clock_h=(time_h+7)%24\n'
        '    sleep=(clock_h>=23)|(clock_h<7)\n'
        '    m_sleep=np.where(sleep, sleep_multiplier, 1.)')
    text = replace_once(text, '*(1.+(sleep_multiplier-1.)*sleep[i]))', '*m_sleep[i])')
    text = replace_once(text, 'R=responsiveness,sleep_indicator=sleep)',
                        'R=responsiveness,sleep_indicator=sleep.astype(float))')
    text = replace_once(text, 'sleep=(clock>=23 || clock<7)?1:0;',
                        'm_sleep=(clock>=23 || clock<7)?sleep_multiplier:1;')
    text = replace_once(text, '*(1+(sleep_multiplier-1)*sleep));', '*m_sleep);')
    return text


def update_gui(text):
    text = replace_once(text, 'import sweep_model as MODEL', 'import MODEL')
    text = replace_once(text,
        '# Historical bands belong to the previous baseline, not the current defaults.\n'
        'LEGACY_REFERENCE = dict(REFERENCE,',
        '# Historical shared-exponent results do not validate the independent sliders.\n'
        'INDEPENDENT_EXPONENTS = frozenset(("e2_feedback_exponent", "n_period_exponent", "n_amplitude_exponent"))\n'
        'LEGACY_REFERENCE = dict({key: value for key, value in REFERENCE.items()\n'
        '                         if key not in INDEPENDENT_EXPONENTS},')
    text = replace_once(text,
        '        ("central_hill_exponent", "Central Hill exponent: E2 feedback and both N pulse maps",\n'
        '         r"$N^*=G_NH_-(E_2;K_N,\\mathbf{h});\\quad H_+(N;1,\\mathbf{h})$"),',
        '        ("e2_feedback_exponent", "E2-to-N feedback exponent: steepness of E2 inhibition of N",\n'
        '         r"$N^*=G_N K_N^{\\mathbf{h_E}}/(K_N^{\\mathbf{h_E}}+E_2^{\\mathbf{h_E}})$"),\n'
        '        ("n_period_exponent", "N-to-GnRH pulse period exponent: steepness of N timing control",\n'
        '         r"$P_0=P_{max}-(P_{max}-P_{min})N^{\\mathbf{h_P}}/(1+N^{\\mathbf{h_P}})$"),\n'
        '        ("n_amplitude_exponent", "N-to-GnRH pulse amplitude exponent: steepness of N pulse size",\n'
        '         r"$\\Delta GnRH=A_G M_{SCN}N^{\\mathbf{h_A}}/(1+N^{\\mathbf{h_A}})$"),')
    text = replace_once(text, 'PARAMETER_LABELS["constant_inflow"]',
        'PARAMETER_LABELS["central_hill_exponent"] = "Shared central exponent (historical)"\n'
        'PARAMETER_LABELS["constant_inflow"]')
    text = replace_once(text, '    activation_exponent=(1., 8.), inhibition_exponent=(1., 8.),',
        '    e2_feedback_exponent=(1., 5.), n_period_exponent=(1., 5.), n_amplitude_exponent=(1., 5.),\n'
        '    activation_exponent=(1., 8.), inhibition_exponent=(1., 8.),')
    text = replace_once(text, 'self.group = next(iter(GROUPS))', 'self.group = "Steepness"')
    text = replace_once(text, 'self.fine_scale = True', 'self.fine_scale = False')
    text = replace_once(text, '"HPG parameter sweep and E2 FFT power"',
        '"Meeting 13: independent HPG exponents and E2 FFT"')
    text = replace_once(text, '"Ultradian rhythm parameters: current baseline and Licinio comparison"',
        '"Meeting 13: independent central exponents (defaults 2.36) and Licinio comparison"')
    text = replace_once(text,
        'self.figure.add_axes([.655, .427, .155, .032]), "Scale: fine around target"',
        'self.figure.add_axes([.655, .427, .155, .032]), "Scale: full range"')
    text = replace_once(text,
        '        """Complete reference table; the slider tabs use these same endpoints."""',
        '        """Earlier shared-exponent sweep, retained only as historical context."""')
    text = replace_once(text,
        'HISTORICAL 8-day ranges for the earlier baseline. These do not validate the current defaults or slider settings.',
        'HISTORICAL 8-day shared-exponent ranges. The three independent exponents have no validated passing ranges.')
    # Keep equations in the other tabs consistent with the three new symbols.
    text = text.replace('K_N}^{h}/(\\mathbf{K_N}^{h}+E_2^h)',
                        'K_N}^{h_E}/(\\mathbf{K_N}^{h_E}+E_2^{h_E})')
    text = text.replace('H_+(N;1,h)', 'H_+(N;1,h_P)', 2)
    text = text.replace('H_+(N;1,h)', 'H_+(N;1,h_A)')
    text = text.replace('H_-(E_2;K_N,h)', 'H_-(E_2;K_N,h_E)')
    text = replace_once(text, 'from pathlib import Path\n',
                        'from common_paths import DATA\n\nfrom pathlib import Path\n')
    text = replace_once(text, 'HERE / "licinio.csv"', 'DATA / "licinio.csv"')
    return text


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(source, output):
    source, output = source.resolve(), output.resolve()
    if source == output or source in output.parents:
        raise ValueError("Output must be outside Meeting 12")
    # The live Meeting 12 GUI imports sweep_model.py. Its model.py is a fixed
    # E2-only comparison model, not the parameterized solver.
    model_path = source / "sweep_model.py"
    if not model_path.is_file():
        model_path = source / "MODEL.py"
    gui_path = source / "parameter_sweep.py"
    files = {
        "MODEL.py": update_model(model_path.read_text(encoding="utf-8")),
        "code/parameter_sweep.py": update_gui(gui_path.read_text(encoding="utf-8")),
        "code/common_paths.py": (Path(__file__).resolve().parent /
                                "meeting13/code/common_paths.py").read_text(encoding="utf-8"),
    }
    for name, content in files.items():
        ast.parse(content, filename=name)
    payload = {name: text.encode("utf-8") for name, text in files.items()}
    payload["data/licinio.csv"] = (source / "licinio.csv").read_bytes()
    manifest = {
        "source_folder": str(source),
        "sources": {p.name: digest(p) for p in (model_path, gui_path, source / "licinio.csv")},
        "meeting12_snapshot": {str(p.relative_to(source)): digest(p)
                               for p in sorted(source.rglob("*")) if p.is_file()},
        "exponent_defaults": dict.fromkeys(EXPONENTS, 2.36),
        "exponent_exploration_range": [1, 5],
        "baseline_note": "Matches Meeting 12's current shared-exponent baseline of 2.36.",
        "historical_ranges": "Not independent-exponent validation",
    }
    payload["data/checks/setup_manifest.json"] = (json.dumps(manifest, indent=2) + "\n").encode("utf-8")
    for name, content in payload.items():
        path = output / name
        if path.exists() and path.read_bytes() != content:
            raise FileExistsError(f"Refusing to replace existing different file: {path}")
    output.mkdir(parents=True, exist_ok=True)
    for name, content in payload.items():
        (output / name).parent.mkdir(parents=True, exist_ok=True)
        (output / name).write_bytes(content)
    print(f"Created/verified {output}; Meeting 12 was read only.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    parser.add_argument("--source", type=Path, default=here / "meeting12")
    parser.add_argument("--output", type=Path, default=here / "meeting13")
    args = parser.parse_args()
    build(args.source, args.output)
