"""End-to-end pipeline: load -> QC -> preprocess -> spectral -> [connectivity] -> report.

Quick start
    python run_pipeline.py --input rec.edf --out results/sub-01
Full control (every parameter, validated; see references/scientific_protocols.md)
    python run_pipeline.py --config analysis.json
Print the default configuration to edit
    python run_pipeline.py --print-default-config --input rec.edf --out results/x

The fully resolved configuration is saved as OUTDIR/config_used.json, so any
run can be repeated exactly with --config OUTDIR/config_used.json (point
output_dir somewhere new).

If QC status is "fail" the pipeline stops after QC (report still written)
unless --force is given.

Exit codes: 0 ok, 2 user/config/data error, 3 stopped by failed QC.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback

from pydantic import ValidationError

from _common import (
    PipelineConfig,
    Provenance,
    SkillError,
    load_config,
    prepare_output_dir,
    quiet_mne,
    write_json,
)


def run(cfg: PipelineConfig, force: bool = False) -> dict:
    import connectivity as con_mod
    import preprocess as prep_mod
    import quality_control as qc_mod
    import spectral_analysis as spec_mod
    from generate_report import render
    from load_data import load_recording

    quiet_mne()
    t0 = time.time()
    prov = Provenance(cfg.model_dump())
    raw, rec, protected = load_recording(cfg.load, prov)
    out = prepare_output_dir(cfg.output_dir, protected, cfg.overwrite)
    write_json(out, "config_used.json", cfg.model_dump())
    write_json(out, "recording.json", rec)

    qc = qc_mod.assess_quality(raw, cfg.qc, prov)
    qc_mod.plot_qc(qc, out, cfg.report)
    write_json(out, "qc.json", qc_mod.public(qc))
    summary = {"output_dir": str(out), "qc_status": qc["status"], "qc_issues": qc["issues"],
               "bad_channels": qc["bad_channels"]}

    if qc["status"] == "fail" and not force:
        prov.warn("pipeline stopped after QC failure (use --force to continue)")
        summary["inputs_unchanged"] = prov.verify_inputs_unchanged()
        prov.write(out)
        summary["report"] = str(render(out))
        summary["stopped_after_qc"] = True
        return summary

    clean, epochs, prep = prep_mod.preprocess(raw, cfg.preprocess, qc, prov)
    del raw
    prep_mod.plot_ica(clean, prep, out, cfg.report)
    summary["derivatives"] = prep_mod.save_derivatives(clean, epochs, out)
    write_json(out, "preprocessing.json", prep_mod.public(prep))

    spec = spec_mod.spectral_analysis(epochs, cfg.spectral, prov)
    spec_mod.write_tables(spec, out)
    spec_mod.plot_spectra(spec, out, cfg.report)
    spec_mod.plot_time_frequency(clean, out, cfg.report, cfg.spectral.fmax)
    write_json(out, "spectral.json", spec_mod.public(spec))
    summary["global_band_power"] = spec["global_band_power"]
    summary["alpha"] = {k: spec["alpha"][k] for k in ("posterior_peak_hz", "aperiodic_exponent_posterior")}

    if cfg.connectivity.enabled:
        con = con_mod.connectivity_analysis(epochs, cfg.connectivity, cfg.spectral.bands, prov)
        con_mod.write_tables(con, out)
        con_mod.plot_connectivity(con, out, cfg.report)
        write_json(out, "connectivity.json", con_mod.public(con))

    prov.step("runtime", seconds=round(time.time() - t0, 1))
    summary["inputs_unchanged"] = prov.verify_inputs_unchanged()
    prov.write(out)
    summary["report"] = str(render(out))
    summary["warnings"] = prov.warnings
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", help="JSON configuration file (validated)")
    ap.add_argument("--input", help="EDF/BDF/FIF/BrainVision(.vhdr) recording")
    ap.add_argument("--out", help="output folder (must not be inside the data folder)")
    ap.add_argument("--montage", default="standard_1020")
    ap.add_argument("--connectivity", action="store_true", help="also compute wPLI/imcoh connectivity")
    ap.add_argument("--no-ica", action="store_true")
    ap.add_argument("--line-freq", type=float, help="force a notch frequency (otherwise auto-detected)")
    ap.add_argument("--title")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--force", action="store_true", help="continue even if QC fails")
    ap.add_argument("--print-default-config", action="store_true")
    a = ap.parse_args(argv)
    try:
        if a.config:
            cfg = load_config(a.config)
            if a.overwrite:
                cfg.overwrite = True
        else:
            if a.print_default_config and not (a.input or a.out):
                # show every default without needing real paths
                a.input, a.out = "<recording>", "<output folder>"
            if not (a.input and a.out):
                raise SkillError("give --config, or both --input and --out")
            d = {"output_dir": a.out, "overwrite": a.overwrite,
                 "load": {"input_path": a.input, "montage": a.montage},
                 "connectivity": {"enabled": a.connectivity},
                 "preprocess": {"ica": {"enabled": not a.no_ica}}}
            if a.line_freq:
                d["preprocess"]["notch"] = a.line_freq
            if a.title:
                d["report"] = {"title": a.title}
            cfg = PipelineConfig.model_validate(d)
        if a.print_default_config:
            print(json.dumps(cfg.model_dump(), indent=2))
            return 0
        summary = run(cfg, force=a.force)
    except SkillError as exc:
        print(json.dumps({"error": str(exc)}))
        return 2
    except ValidationError as exc:  # pydantic: parameter out of range, unknown key
        print(json.dumps({"error": f"invalid parameters: {exc}"}))
        return 2
    except Exception as exc:  # unexpected: report, never hide
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    if summary.get("inputs_unchanged") is False:
        summary["error"] = ("an input file changed during the run (see provenance.json warnings); "
                            "the results are not reproducible and must not be used")
        print(json.dumps(summary, indent=2, default=str))
        return 1
    print(json.dumps(summary, indent=2, default=str))
    return 3 if summary.get("stopped_after_qc") else 0


if __name__ == "__main__":
    sys.exit(main())
