import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyArrowPatch
import matplotlib.patheffects as pe

# ── Data ────────────────────────────────────────────────────────────────────
DATA = {
    "GNB1":  {"sub": "p.Lys57Glu",        "values": {"BASO":0.7569,"EOS":0.6411,"HCT":0.1628,"HGB":0.1224,"LYM":0.263,"MCH":0.661,"MCHC":0.1406,"MCV":0.6795,"MONO":0.1098,"MPV":0.2024,"NEU":0.6479,"PLT":0.1783,"RBC":0.5167,"RDW":0.1267,"WBC":0.4629}},
    "IDH2":  {"sub": "p.Arg140Gln",        "values": {"BASO":0.2796,"EOS":1.408,"HCT":0.2947,"HGB":0.3038,"LYM":0.1069,"MCH":0.1728,"MCHC":0.1,"MCV":0.1514,"MONO":0.3482,"MPV":0.1772,"NEU":1.2275,"PLT":0.424,"RBC":0.1517,"RDW":0.8622,"WBC":0.9519}},
    "SRSF2": {"sub": "p.Pro95Leu",         "values": {"BASO":0.2166,"EOS":0.7806,"HCT":0.6793,"HGB":0.8956,"LYM":0.5432,"MCH":0.4828,"MCHC":0.8563,"MCV":0.2129,"MONO":0.6172,"MPV":0.371,"NEU":0.347,"PLT":0.4656,"RBC":0.5053,"RDW":1.5336,"WBC":0.0074}},
    "SF3B1": {"sub": "p.Lys700Glu",        "values": {"BASO":0.7734,"EOS":0.0335,"HCT":1.1372,"HGB":1.2022,"LYM":0.6124,"MCH":0.9214,"MCHC":0.1563,"MCV":1.1786,"MONO":0.0699,"MPV":0.1365,"NEU":0.1846,"PLT":0.4679,"RBC":1.5712,"RDW":1.5471,"WBC":0.5231}},
    "ASXL1": {"sub": "p.Gly646fs*12",      "values": {"BASO":0.1133,"EOS":0.1282,"HCT":0.0702,"HGB":0.0721,"LYM":0.0103,"MCH":0.2452,"MCHC":0.0036,"MCV":0.2943,"MONO":0.4921,"MPV":0.0549,"NEU":0.2276,"PLT":0.1239,"RBC":0.2045,"RDW":0.5635,"WBC":0.2442}},
    "JAK2":  {"sub": "p.Val617Phe",        "values": {"BASO":0.5011,"EOS":0.2293,"HCT":0.4987,"HGB":0.2998,"LYM":0.6453,"MCH":0.066,"MCHC":0.549,"MCV":0.124,"MONO":0.1987,"MPV":0.2298,"NEU":0.9328,"PLT":1.8258,"RBC":0.3622,"RDW":1.4021,"WBC":0.8174}},
}

GENES  = list(DATA.keys())           # 6 axes
PHENOS = ["BASO","EOS","HCT","HGB","LYM","MCH","MCHC","MCV","MONO","MPV","NEU","PLT","RBC","RDW","WBC"]
N      = len(GENES)
MAX_VAL = 1.85

PHENO_COLORS = [
    "#D64545","#E07B39","#C9A227","#5BAD6F","#3A9ABF","#7B62B5",
    "#C2467A","#2BAE9A","#5E8FC2","#9AB84A","#D96040","#5578C8",
    "#8ABF5A","#C8963A","#6655CC"
]

# ── Geometry helpers ─────────────────────────────────────────────────────────
def spoke_angle(i):
    return np.pi / 2 - 2 * np.pi * i / N   # start at top, go clockwise

def polar_xy(i, val, R=1.0):
    r = val / MAX_VAL * R
    a = spoke_angle(i)
    return r * np.cos(a), r * np.sin(a)

# ── Figure ───────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(14, 14), dpi=200, facecolor='white')
ax  = fig.add_axes([0.05, 0.12, 0.90, 0.82])   # leave room for legend below
ax.set_aspect('equal')
ax.set_xlim(-1.55, 1.55)
ax.set_ylim(-1.55, 1.55)
ax.axis('off')
ax.set_facecolor('white')

# ── Grid rings ───────────────────────────────────────────────────────────────
ring_vals = [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, MAX_VAL]
for rv in ring_vals:
    pts = [polar_xy(i, rv) for i in range(N)] + [polar_xy(0, rv)]
    xs, ys = zip(*pts)
    lw  = 1.2 if rv == 1.0 else 0.55
    col = '#b0b8c8' if rv == 1.0 else '#d8dce6'
    ax.plot(xs, ys, color=col, lw=lw, zorder=1)
    # ring value label (placed slightly right of top spoke)
    if rv in [0.5, 1.0, 1.5]:
        lx = 0.03
        ly = rv / MAX_VAL + 0.025
        ax.text(lx, ly, f'{rv:.1f}', fontsize=7, color='#8892a8',
                ha='left', va='bottom', fontfamily='monospace', zorder=5)

# ── Spokes ───────────────────────────────────────────────────────────────────
for i in range(N):
    x, y = polar_xy(i, MAX_VAL)
    ax.plot([0, x], [0, y], color='#c0c8d8', lw=0.9, zorder=1)

# ── Axis labels: gene name + mutation on separate lines, offset from spoke end ─
label_pad  = 0.13   # distance beyond ring edge
sub_offset = 0.115  # additional radial offset for mutation line

for i, gene in enumerate(GENES):
    a   = spoke_angle(i)
    cos_a, sin_a = np.cos(a), np.sin(a)

    eps = 0.15
    ha = 'center' if abs(cos_a) < eps else ('left' if cos_a > 0 else 'right')

    # Base radial positions
    tip_r = 1.0 + label_pad
    gx = cos_a * tip_r
    gy = sin_a * tip_r
    sx = cos_a * (tip_r + sub_offset)
    sy = sin_a * (tip_r + sub_offset)

    if sin_a > eps:
        # Upper diagonal spokes (GNB1 at top, IDH2 upper-right, JAK2 upper-left)
        # Swap so gene is closer to ring, mutation further out
        gx, sx = sx, gx
        gy, sy = sy, gy
        va_gene = 'top'
        va_sub  = 'bottom'
        # For the diagonal upper spokes (IDH2 & JAK2, not GNB1),
        # add perpendicular (vertical) separation
        if abs(cos_a) > eps:
            gy += 0.12   # push gene name up
            sy -= 0.12   # push mutation label down
    elif sin_a < -eps:
        va_gene = 'bottom'
        va_sub  = 'top'
    else:
        va_gene = 'center'
        va_sub  = 'center'
        gy += 0.07
        sy -= 0.07

    ax.text(gx, gy, gene,
            fontsize=13, fontweight='bold', color='#1a1f2e',
            ha=ha, va=va_gene, fontfamily='DejaVu Sans', zorder=10)

    ax.text(sx, sy, DATA[gene]['sub'],
            fontsize=7.5, color='#7080a0', style='italic',
            ha=ha, va=va_sub, fontfamily='DejaVu Sans', zorder=10)

# ── Phenotype polygons ────────────────────────────────────────────────────────
for pi, pheno in enumerate(PHENOS):
    color = PHENO_COLORS[pi]
    pts   = [polar_xy(i, DATA[gene]['values'][pheno]) for i, gene in enumerate(GENES)]
    pts.append(pts[0])   # close
    xs, ys = zip(*pts)

    ax.fill(xs[:-1], ys[:-1], color=color, alpha=0.06, zorder=2)
    ax.plot(xs, ys, color=color, lw=1.3, alpha=0.82, zorder=3)
    ax.scatter(xs[:-1], ys[:-1], color=color, s=18, zorder=4, alpha=0.9, linewidths=0)

# ── Title ─────────────────────────────────────────────────────────────────────
ax.text(0, 1.52, 'Somatic Variants · Radar Plot',
        fontsize=18, fontweight='bold', ha='center', va='center',
        color='#1a1f2e', fontfamily='DejaVu Serif')
ax.text(0, 1.42, 'Absolute effect size by blood cell phenotype — BCX3',
        fontsize=9.5, ha='center', va='center',
        color='#6070a0', fontfamily='DejaVu Sans')

# ── Legend ────────────────────────────────────────────────────────────────────
legend_ax = fig.add_axes([0.04, 0.01, 0.92, 0.10])
legend_ax.axis('off')
legend_ax.set_facecolor('white')

cols = 8
rows = (len(PHENOS) + cols - 1) // cols
for pi, pheno in enumerate(PHENOS):
    col = pi % cols
    row = pi // cols
    x = col / cols + 0.01
    y = 1.0 - row / rows - 0.1
    color = PHENO_COLORS[pi]
    legend_ax.plot([x, x + 0.045], [y, y], color=color, lw=2.5,
                   transform=legend_ax.transAxes)
    legend_ax.scatter([x + 0.023], [y], color=color, s=22, zorder=5,
                      transform=legend_ax.transAxes)
    legend_ax.text(x + 0.055, y, pheno, fontsize=12, va='center',
                   color='#2a2f3e', fontfamily='monospace',
                   transform=legend_ax.transAxes)

# ── Save ──────────────────────────────────────────────────────────────────────
out = '/mnt/user-data/outputs/somatic_variants_radar.png'
fig.savefig(out, dpi=200, bbox_inches='tight', facecolor='white')
print(f'Saved: {out}')
