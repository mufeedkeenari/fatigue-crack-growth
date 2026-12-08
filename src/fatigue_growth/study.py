"""Reproduce published growth curves and evaluate transfer across laboratories."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np

from .analysis import align_by_position, leave_one_lab_out, regression_data

SOURCE_URL = "https://zenodo.org/records/3891441/files/data.zip?download=1"
SOURCE_SHA256 = "3be2d8143d0a4557672db30a613788c2c79cf27b7e9e263f90e9a65b71fef25a"
WINDOW_MM = (9.0, 29.0)
FIGURES = {
    15: ("9_AC_60_F_1_recto", "9_AC_60_F_1_verso"),
    16: ("6_AC_60_FF_1_recto", "9_AC_60_FF_1_recto", "9_AC_60_FF_1_verso"),
}
# Team 6's series was acquired by Team 4 at GeM. Treat both as a single lab.
LAB_BY_TEAM = {"1": "1", "4": "4 / 6", "6": "4 / 6", "9": "9", "11": "11", "12": "12"}


def _load_archive(path: Path | None):
    if path is None:
        with urlopen(SOURCE_URL, timeout=45) as response:
            data = response.read()
    else:
        data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != SOURCE_SHA256:
        raise ValueError("Archive SHA-256 does not match the versioned Zenodo data.zip.")
    return ZipFile(io.BytesIO(data))


def _table(archive, member):
    with archive.open(member) as raw, io.TextIOWrapper(raw, encoding="utf-8") as text:
        reader = csv.reader(text, delimiter=";")
        next(reader)
        return np.asarray([[float(x), float(y)] for x, y in reader])


def run_study(archive: ZipFile, output: Path):
    """Write per-point curve reconstructions and a lab transfer report."""
    output.mkdir(parents=True, exist_ok=True)
    traces = {}
    observations = {}
    alignments = {}
    for name in sorted(archive.namelist()):
        fields = name.removesuffix("_cgr.csv").split("_")
        if (not name.endswith("_cgr.csv") or len(fields) != 6
                or fields[1:3] != ["AC", "60"] or fields[0] not in LAB_BY_TEAM
                or fields[3] not in ("F", "FF") or fields[4] != "1"
                or fields[5] not in ("recto", "verso")):
            continue
        trace_id = name.removesuffix("_cgr.csv")
        trace = align_by_position(_table(archive, name), _table(archive, trace_id + "_sif.csv"))
        traces[trace_id] = trace
        load_kn = {"F": 16.0, "FF": 22.5}[fields[3]]
        y, x = regression_data(trace, load_kn, WINDOW_MM)
        lab = LAB_BY_TEAM[fields[0]]
        observations[trace_id] = (lab, y, x)
        alignments[trace_id] = {
            "laboratory": lab, "nominal_peak_force_kn": load_kn, "method": trace.method,
            "outside_intensity_support": trace.outside_support, "regression_points": len(y),
        }

    comparisons = {}
    with (output / "curves.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["figure", "trace", "position_mm", "delta_k_mpa_sqrt_m", "da_dn_um_cycle"])
        for figure, series in FIGURES.items():
            for trace_id in series:
                trace = traces[trace_id]
                measured = np.column_stack([trace.intensity_mpa_sqrt_m, trace.rate_um_cycle])
                # The paired export's header lists the columns in reverse order.
                published = _table(archive, trace_id + "_cgr_vs_sif.csv")
                if len(measured) > len(published):
                    raise ValueError(f"Published export is shorter than reconstructed {trace_id}.")
                error = np.abs(measured - published[:len(measured)])
                if not np.allclose(measured, published[:len(measured)], rtol=0, atol=1e-6):
                    raise ValueError(f"Reconstructed points differ from published {trace_id}.")
                comparisons[trace_id] = {
                    "figure": figure, "matched_points": len(measured),
                    "additional_published_points": len(published) - len(measured),
                    "max_delta_k_error": float(error[:, 0].max()),
                    "max_rate_error": float(error[:, 1].max()),
                }
                writer.writerows((figure, trace_id, p, k, g)
                                 for p, (k, g) in zip(trace.position_mm, measured))

    transfer = leave_one_lab_out(observations)
    report = {
        "source_sha256": SOURCE_SHA256, "position_window_mm": WINDOW_MM,
        "published_curve_comparison": comparisons, "trace_alignment": alignments,
        "leave_one_lab_out": transfer,
    }
    (output / "results.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    _plot(output / "fatigue-growth.png", traces, transfer)
    return report


def _plot(path, traces, transfer):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import NullFormatter, ScalarFormatter

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.25), gridspec_kw={"width_ratios": [1, 1, 1.25]})
    fig.suptitle("Fatigue crack growth in perforated 316L stainless steel",
                 x=0.075, y=0.97, ha="left", weight="bold", fontsize=14)
    colors = ["#006f73", "#bd5722", "#5356a0"]
    for ax, (figure, series) in zip(axes, FIGURES.items()):
        ax.set_title(f"Figure {figure} · {'16' if figure == 15 else '22.5'} kN nominal")
        for color, trace_id in zip(colors, series):
            trace = traces[trace_id]
            keep = (trace.intensity_mpa_sqrt_m > 0) & (trace.rate_um_cycle > 0)
            team, *_, face = trace_id.split("_")
            ax.scatter(trace.intensity_mpa_sqrt_m[keep], trace.rate_um_cycle[keep],
                       s=8, alpha=0.5, color=color, label=f"Team {team}, {face}")
        ax.set(xscale="log", yscale="log", xlabel="Stress intensity range (MPa√m)")
        ax.set_xticks([10, 20, 40, 60])
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("Crack growth rate (µm/cycle)")
    chart = axes[2]
    labels = ["Nominal edge crack", "Source local ΔK", "Source local ΔK + position"]
    labs = sorted(next(iter(transfer.values()))["labs"], key=lambda lab: int(lab.split()[0]))
    for index, ((_, item), color, label) in enumerate(zip(transfer.items(), colors, labels)):
        x = np.arange(len(labs)) + (index - 1) * 0.23
        chart.bar(x, [item["labs"][lab]["log_rmse"] for lab in labs],
                  width=0.21, color=color, label=label)
    chart.set_title("Transfer to a held-out lab")
    chart.set(xlabel="Held-out lab (team numbers)", ylabel="RMSE in ln(growth rate)",
              xticks=np.arange(len(labs)), xticklabels=labs)
    chart.legend(frameon=False, fontsize=8)
    fig.tight_layout(rect=(0.025, 0.025, 0.995, 0.885))
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Use a local copy of the Zenodo data.zip")
    parser.add_argument("--output", type=Path, default=Path("output"))
    args = parser.parse_args(argv)
    try:
        with _load_archive(args.archive) as archive:
            result = run_study(archive, args.output)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")
    matches = sum(item["matched_points"] for item in result["published_curve_comparison"].values())
    print(f"Reconstructed {matches:,} published curve points.")
    for name, model in result["leave_one_lab_out"].items():
        print(f"{name}: held-out log RMSE {model['log_rmse']:.3f}")
    print(f"Results written to {args.output}")


if __name__ == "__main__":
    main()
