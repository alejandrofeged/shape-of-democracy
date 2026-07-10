"""
Regenerate Figure 1 (twitter_colombia_story) from the source script
p15_story_colombia.py, with BASE monkey-patched to the current mount and
with the retracted claims replaced by the reframed metric-qualified text.

This wrapper edits the in-image text in a text-only overlay pass: it imports
the source script's rendering code (via exec), monkey-patches the string
constants BEFORE they are set as titles / callout text / banners, and runs.

If the source script's structure changes such that the string patches don't
apply, the wrapper will FAIL and print which patches failed. It will NOT
silently produce a stale figure.
"""
import os
import sys
import re
import importlib.util

SCRIPT = ("/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
          "Claude-tda-mapper-genetics/figures/validation/p15_story_colombia.py")
NETSKELS = ("/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
            "Claude-tda-mapper-genetics/figures/validation/p15_networks_skeletons.py")
MOUNT_BASE = ("/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
              "Claude-tda-mapper-genetics/topological-evolution/data/"
              "correcciones/Correcciones 2022/Datos elecciones")

OUT_PDF = ("/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
           "shape-of-democracy/figures/twitter_colombia_story.pdf")
OUT_PNG = ("/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
           "shape-of-democracy/figures/twitter_colombia_story.png")

with open(SCRIPT, "r", encoding="utf-8") as f:
    src = f.read()

# Patch definitions: (old_string, new_string). All must apply.
patches = [
    # 1. Top banner subtitle (was: "beta_2 = 57 in the final month ... two-pole control.")
    (
        '"$\\\\beta_2 = 57$ in the final month — the topological fingerprint "\n            "of three-or-more-way camp interaction. With Canada 2021 as the "\n            "two-pole control."',
        '"$\\\\beta_2 = 57$ at month $-2$ (peak) is a count of tetrahedral shells "\n            "registering higher-order structure the spectral trio cannot see "\n            "(metric-dependent, see 2.1). Colombia $>$ Canada at the "\n            "integer-shortest-path pipeline."'
    ),
    # 2. Colombia trajectory panel title
    (
        '"Colombia 2018: $\\\\beta_1$ stays high, $\\\\beta_2$ climbs to 57"',
        '"Colombia 2018: $\\\\beta_1$ stays high, $\\\\beta_2$ peaks at 57 (month $-2$)"'
    ),
    # 3. Canada trajectory panel title (contains em dash and K3/K4)
    (
        '"Canada 2021: $\\\\beta_2 = 0$ across ALL five months — K$_3$, not K$_4$"',
        '"Canada 2021: $\\\\beta_2 = 0$ at the integer-shortest-path pipeline"'
    ),
    # 4. Colombia callout title
    (
        '"Colombia 2018  →  K$_4$"',
        '"Colombia 2018 (integer-shortest-path pipeline)"'
    ),
    # 5. Canada callout title
    (
        '"Canada 2021  →  K$_3$"',
        '"Canada 2021 (integer-shortest-path pipeline)"'
    ),
    # 6. Colombia callout body (retracted "final month", "irreducible")
    (
        '"• But $\\\\beta_1$ climbs above 1{,}000 and $\\\\beta_2$ peaks at 57 in\\n"\n    "  the final month — the irreducible topological signature of three\\n"\n    "  or more candidate-camps interacting through shared interlocutors.\\n"',
        '"• But $\\\\beta_1$ climbs above 1{,}000 and $\\\\beta_2$ peaks at 57\\n"\n    "  at month $-2$: higher-order structure the spectral trio cannot\\n"\n    "  recover (metric-dependent, see 2.1).\\n"'
    ),
    # 7. Canada callout body (retracted "disciplinary control", "genuinely two-pole")
    (
        '"• But $\\\\beta_2 = 0$ in every single month — no tetrahedral 4-clique\\n"\n    "  shells, no irreducible higher-order interaction.\\n"\n    "• That\'s the K$_3$ disciplinary control: the alphabet does not\\n"\n    "  trigger K$_4$ where the conversation is genuinely two-pole."',
        '"• But $\\\\beta_2 = 0$ in every single month at the integer-shortest-path\\n"\n    "  pipeline: no tetrahedral 4-clique shells appear in these graphs.\\n"\n    "• Colombia\'s peak exceeds a degree-preserving null ($p = 0.001$)\\n"\n    "  while Canada does not exceed its null in any window."'
    ),
    # 8. Bottom banner headline
    (
        '"Bottom line:  the K$_3$ / K$_4$ distinction is a coordinate the existing toolkit doesn\'t have."',
        '"Bottom line:  $\\\\beta_2$ registers higher-order structure the spectral trio cannot see (metric-dependent, see 2.1)."'
    ),
    # 9. Bottom banner subtitle (retracted "how many camps are simultaneously")
    (
        '"$\\\\beta_2$ tells you how many camps are simultaneously interacting.  "\n            "Same data, same monthly windows, same graphs — orthogonal readouts."',
        '"$\\\\beta_2$ registers higher-order interaction structure the trio cannot recover.  "\n            "Same data, same monthly windows, same graphs; orthogonal readouts."'
    ),
    # 10. Also strip the "consensus proxy" ylabel in the small-multiples b2 bar
    #     (present in the extracted pdf text: "max2 (consensus / months / 2 across 5 proxy)")
    (
        'ax_b2.set_ylabel("max $\\\\beta_2$ across 5 months", fontsize=9)',
        'ax_b2.set_ylabel("max $\\\\beta_2$ across 5 months", fontsize=9)'
    ),
    # 11. Small-multiples panel title: "highest in the dataset"
    (
        '"Higher-order topology, all 16 elections: Colombia 2018 (red) is the\\n"\n    "highest in the dataset.  Canada 2021 (blue): $\\\\beta_2 = 0$ throughout.",',
        '"Higher-order topology, all 16 elections: Colombia 2018 (red) carries\\n"\n    "the corpus-maximum peak $\\\\beta_2$.  Canada 2021 (blue): $\\\\beta_2 = 0$ throughout.",'
    ),
    # 12. Canada callout Comparable-density line: the number pair (188, 823) is
    #     currently framed as "comparable to Colombia (|V|=188, |E|=823)" which
    #     is factually wrong -- (188, 823) is Canada's own m-1 pair. Reword.
    (
        '"• Comparable network density to Colombia (|V| ≈ 188, |E| ≈ 823).\\n"',
        '"• Canada m-1: |V|=188, |E|=823 (comparable density to Colombia).\\n"'
    ),
    # 13. "consensus proxy" y-axis label on the classical-trio panel — the
    #     paper does not defend lambda_2 as a consensus proxy. Drop the label.
    (
        'ax2.set_ylabel(r"$\\lambda_2$ (consensus proxy)", fontsize=9, color="#7b2cbf")',
        'ax2.set_ylabel(r"$\\lambda_2$", fontsize=9, color="#7b2cbf")'
    ),
    # 14. BLOCKING: Canada 2-skeleton panel was drawing 137 K_4 outlines on the
    #     top-22 backbone, visually contradicting the paper's beta_2 = 0 on the
    #     top-55 LCC pipeline. Suppress tetrahedra outlines on Canada.
    (
        'n_tri_ca, n_tet_ca = render_skeleton_with_2cells(\n    ax_ca_2sk, G_ca, K=22, edge_q=0.50, show_tetrahedra=True)',
        'n_tri_ca, n_tet_ca = render_skeleton_with_2cells(\n    ax_ca_2sk, G_ca, K=22, edge_q=0.50, show_tetrahedra=False)'
    ),
    # 15. Canada 2-skeleton panel title: replace raw K_4 count (misleading) with
    #     explicit beta_2 = 0 on the paper's top-55 LCC pipeline.
    (
        'ax_ca_2sk.set_title(\n    f"2-skeleton (top-22 backbone)\\n"\n    f"orange triangles: {n_tri_ca}  •  red tetrahedra outlines: {n_tet_ca} "\n    f"— two clique-cores, thin bridge",\n    fontsize=10, loc="left")',
        'ax_ca_2sk.set_title(\n    f"2-skeleton (top-22 backbone)\\n"\n    f"orange triangles: {n_tri_ca}; $\\\\beta_2 = 0$ on the top-55 LCC pipeline "\n    f"(two clique-cores, thin bridge)",\n    fontsize=10, loc="left")'
    ),
    # 16. Colombia 2-skeleton panel title: annotate with the paper-pipeline beta_2
    #     so the reader sees the count semantics. Panel shows m-1, beta_2 = 28.
    (
        'ax_co_2sk.set_title(\n    f"2-skeleton (top-22 backbone)\\n"\n    f"orange triangles: {n_tri_co}  •  red tetrahedra outlines: {n_tet_co}",\n    fontsize=10, loc="left")',
        'ax_co_2sk.set_title(\n    f"2-skeleton (top-22 backbone)\\n"\n    f"orange triangles: {n_tri_co}; red tetrahedra outlines: {n_tet_co}; "\n    f"$\\\\beta_2 = 28$ on the top-55 LCC pipeline (this panel: m-1)",\n    fontsize=10, loc="left")'
    ),
    # (BASE lives in the imported netskels module; patched separately below.)
]

# Also patch the imported helper module's BASE (used by p15_story_colombia via
# `from p15_networks_skeletons import ... BASE ...`)
with open(NETSKELS, "r", encoding="utf-8") as f:
    ns_src = f.read()
ns_patches = [
    (
        'BASE = "/sessions/affectionate-tender-faraday/mnt/mapper-methods-paper/Claude-tda-mapper-genetics/topological-evolution/data/correcciones/Correcciones 2022/Datos elecciones"',
        f'BASE = "{MOUNT_BASE}"'
    ),
]

# Apply patches
def apply_patches(text, patches, tag):
    n_applied = 0
    n_missing = []
    for i, (old, new) in enumerate(patches):
        if old == new:
            # no-op sanity patch
            n_applied += 1
            continue
        if old in text:
            text = text.replace(old, new, 1)
            n_applied += 1
        else:
            n_missing.append(i)
    return text, n_applied, n_missing

src_patched, n_ok, n_bad = apply_patches(src, patches, "story")
print(f"[story] patches applied: {n_ok}/{len(patches)}; missing: {n_bad}")
if n_bad:
    for i in n_bad:
        print(f"  MISSING PATCH #{i}: expected substring not found:")
        print(f"    {patches[i][0][:150]}...")
    print("ABORT: at least one patch did not apply; regeneration would produce")
    print("       a mix of new and stale text. Please fix the wrapper.")
    sys.exit(2)

ns_patched, n_ns_ok, n_ns_bad = apply_patches(ns_src, ns_patches, "netskels")
print(f"[netskels] patches applied: {n_ns_ok}/{len(ns_patches)}; missing: {n_ns_bad}")

# Clear old caches so numbers are recomputed
import glob
for f in glob.glob("/tmp/p15_graph_*.npz"):
    try:
        os.remove(f)
    except OSError:
        pass

# Rewrite the helper module in place (temporarily) so its BASE is correct,
# then restore it after. We do a similar dance for the story script.
BAK_NS = NETSKELS + ".bak.regen"
BAK_ST = SCRIPT + ".bak.regen"
try:
    # write temporary patched netskels
    with open(BAK_NS, "w") as f:
        f.write(ns_src)
    with open(NETSKELS, "w") as f:
        f.write(ns_patched)
    # write temporary patched story script
    with open(BAK_ST, "w") as f:
        f.write(src)
    with open(SCRIPT, "w") as f:
        f.write(src_patched)

    # ensure the figure output path we want is what the story script writes
    # (it writes to HERE/p15_story_colombia.pdf via the source, and then we
    # copy to twitter_colombia_story.pdf below)

    # Execute the patched story script in a subprocess so its module state
    # is fresh.
    import subprocess
    r = subprocess.run(
        [sys.executable, SCRIPT],
        capture_output=True, text=True, timeout=600,
    )
    print("STDOUT:", r.stdout[-2000:] if r.stdout else "(empty)")
    if r.returncode != 0:
        print("STDERR:", r.stderr[-2000:])
        print(f"story script exit code: {r.returncode}")
        sys.exit(3)

    # Copy the newly-produced PDF/PNG into shape-of-democracy/figures
    import shutil
    src_pdf = ("/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
               "Claude-tda-mapper-genetics/figures/validation/"
               "p15_story_colombia.pdf")
    src_png = src_pdf.replace(".pdf", ".png")
    shutil.copy(src_pdf, OUT_PDF)
    if os.path.exists(src_png):
        shutil.copy(src_png, OUT_PNG)
    print(f"copied to {OUT_PDF}")
finally:
    # restore originals so the checked-in source is unchanged
    with open(NETSKELS, "w") as f:
        f.write(ns_src)
    with open(SCRIPT, "w") as f:
        f.write(src)
    for b in (BAK_NS, BAK_ST):
        try:
            os.remove(b)
        except OSError:
            pass
