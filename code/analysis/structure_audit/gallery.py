"""Reconstruct the original selection and show complete domains under the scored TM-align fits."""

import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pymol import cmd

from references import DOM, OUT, ROOT, check, read, save
from score import align

INK, GREY, TEAL, AMBER = "#172d44", "#485e73", "#006e80", "#be5824"


def render(obs, row, directory):
    prediction = ROOT/obs["file"]
    domain = row["domain"]
    transform = directory/"rotation.txt"
    fit = align(prediction, domain, transform)
    for key, v in fit.items():
        check(float(row[key]) == v, ("Scored fit changed", key, domain))
    coeff = np.array([line.split()[1:] for line in transform.read_text().splitlines()
                      if line.split()[:1] in (["0"], ["1"], ["2"])], float)
    check(coeff.shape == (3, 4), domain)
    check(abs(np.linalg.det(coeff[:, 1:])-1) < 1e-7, domain)
    cmd.reinitialize()
    cmd.set("max_threads", 4)
    cmd.load(str(DOM/domain), "expref")
    cmd.load(str(prediction), "estimate")
    # Apply the scoring transform directly. PyMOL performs no fitting or outlier rejection here.
    xyz = cmd.get_coords("estimate", 1)
    moved = xyz @ coeff[:, 1:].T + coeff[:, 0]
    cmd.load_coords(moved, "estimate", 1)
    check(np.max(np.abs(cmd.get_coords("estimate", 1) - moved)) < 1e-4, "Transform mismatch")
    check(cmd.count_atoms("expref and name CA") == fit["ref_length"], domain)
    check(cmd.count_atoms("estimate and name CA") == fit["query_length"], domain)
    cmd.hide("everything")
    cmd.show("cartoon", "all")
    cmd.set_color("copper", [.93, .48, .20])
    cmd.set_color("ocean", [.01, .49, .59])
    cmd.color("copper", "expref")
    cmd.color("ocean", "estimate")
    cmd.set("cartoon_transparency", .23, "expref")
    cmd.set("cartoon_loop_radius", .24)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("antialias", 2)
    cmd.set("ambient", .51)
    cmd.set("spec_reflect", .16)
    cmd.set("ray_shadows", 0)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.orient("all")
    cmd.zoom("all", buffer=1.6)
    image = directory/(domain+".png")
    cmd.ray(700, 580)
    cmd.png(str(image))
    return plt.imread(image)


def old_alignment(r):
    # Match the earlier all-atom PyMOL workflow to explain the printed RMSD labels.
    cmd.reinitialize()
    cmd.load(str(ROOT/r["reference"]), "expref")
    cmd.load(str(ROOT/r["file"]), "estimate")
    cmd.remove("solvent or organic or inorganic")
    v = cmd.align("estimate", "expref", object="legacy_fit")
    return dict(family=r["family"], index=r["index"], pymol_version=cmd.get_version()[0],
                old_rmsd=v[0], atoms_after=v[1], iterations=v[2], before_rmsd=v[3],
                atoms_before=v[4], domain_ca_rmsd=r["rmsd"], tm_ref=r["tm_ref"],
                plddt_ca=r["plddt_ca"])


def main():
    obs = read(OUT/"observations.csv")
    save("legacy_gallery", [old_alignment(r) for r in obs if int(r["legacy"])])
    exemplars = {r["observation"]: r for r in obs if int(r["gallery"])}
    order = ["RRM", "SH3", "WW", "zf-C2H2", "Kunitz", "PDZ", "Pkinase", "Defensin_beta"]
    scores = [r for r in read(OUT/"domain_scores.csv")
              if r["observation"] in exemplars and r["analysis"] == "primary"]
    scores.sort(key=lambda r: (order.index(r["family"]), int(r["repeat"])))
    check(len(scores) == 11, "Missing panels")
    fig, axes = plt.subplots(3, 4, figsize=(14, 11.6))
    fig.subplots_adjust(left=.022, right=.978, top=.864, bottom=.08, wspace=.055, hspace=.49)
    fig.text(.04,.955,"Highest-confidence AlphaFold2 predictions against complete domains",
             fontsize=19, color=INK, weight="bold")
    fig.text(.04,.917,"One SA prediction per family, chosen by mean Cα confidence. Repeated domains share the same prediction.",
             fontsize=12, color=GREY)
    with tempfile.TemporaryDirectory() as folder:
        for ax, r in zip(axes.flat, scores):
            ex = exemplars[r["observation"]]
            im = render(ex, r, Path(folder))
            ax.imshow(im)
            ax.set_axis_off()
            label = r["family"].replace("Defensin_beta","Defensin β")
            if int(ex["n_domains"]) > 1:
                label += "   ·   repeat "+r["repeat"]
            ax.set_title(label, fontsize=13, weight="bold", color=INK, pad=4)
            metrics = f"TM {float(r['tm_ref']):.3f}    RMSD {float(r['rmsd']):.2f} Å"
            ax.text(.5,-.045,metrics,transform=ax.transAxes,ha="center",va="top",fontsize=11.4,color=INK)
            desc = f"{r['aligned']}/{r['ref_length']} aligned    pLDDT {float(ex['plddt_ca']):.1f}"
            ax.text(.5,-.16,desc,transform=ax.transAxes,ha="center",va="top",fontsize=10.6,color=GREY)
    legend = axes.flat[-1]
    legend.set_axis_off()
    for y, txt, c in [(.87,"SA prediction",TEAL),(.70,"Reference domain",AMBER)]:
        legend.text(.06,y,txt,transform=legend.transAxes,color=c,fontsize=13,weight="bold")
    legend.text(.06,.53,"TM uses the observed reference\\nlength. Counts give aligned\\nresidues over that length.\\nRMSD uses aligned Cα pairs.\\nThe views retain unaligned\\nregions of both structures.".replace("\\n","\n"),
                transform=legend.transAxes,fontsize=11.4,va="top",linespacing=1.42,color=INK)
    fig.text(.04,.018,"These selected examples describe predicted geometry. The distribution figure shows all 50 SA predictions per family.",
             fontsize=11,color=GREY)
    fig.savefig(OUT/"figure5.png", dpi=185, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
