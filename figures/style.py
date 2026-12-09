"""Shared colours for all figure scripts (MetBrewer "Signac"; numbers = position in the palette, 1-14).

Change a colour here and every figure that imports it follows. Fixed meanings across figures:
  -dim2 / +dim2, heatmap ends, genomic contexts, TE orders.
Palette #4 and #5 (strong reds) are not used for anything that covers a large area.
"""
SIGNAC = ["#fbe183", "#f4c40f", "#fe9b00", "#d8443c", "#9b3441", "#de597c", "#e87b89",
          "#e6a2a6", "#aa7aa1", "#9f5691", "#633372", "#1f6e9c", "#2b9b81", "#92c051"]


def sig(i):
    """Signac colour by its 1-based palette number."""
    return SIGNAC[i - 1]


# genotype
COL_MINUS = sig(12)          # -dim2 (no functional dim2)   #1f6e9c
COL_PLUS = sig(2)            # +dim2 (functional dim2)      #f4c40f

# diverging heatmaps (mutant - WT): negative end, centre, positive end
HEAT_NEG, HEAT_MID, HEAT_POS = sig(13), "#ffffff", sig(6)   # #2b9b81, white, #de597c

# genomic contexts (Supp Fig 1a): gentle pinks with a contrasting teal
CONTEXT_COLORS = {"CDS": sig(13), "TE": sig(7), "intergenic": sig(9)}   # #2b9b81, #e87b89, #aa7aa1

# TE orders (order bars)
ORDER_COLORS = {"LTR": sig(11), "LINE": sig(13), "SINE": sig(10), "DNA": sig(3), "RC": sig(9), "Unknown": "#bdbdbd"}

# other
COL_AFFECTED = sig(9)        # copies with a Dim2-dependent gain (Supp Fig 1c bars)   #aa7aa1
COL_LINE = sig(11)           # reference lines (500 bp marks)            #633372
COL_PCT_LINE = sig(1)        # "% copies affected" line (Supp Fig 1c)   #fbe183
GREY_LIGHT, GREY_MID, GREY_LINK = "#e5e5e5", "#c9c9c9", "#9a9a9a"

# evolved lines (Fig 1d-g, Supp Fig 3)
# TE callers (as in TE_01_SV_TE.py)
CALLER_COLORS = {"pbsv + TrEMOLO": sig(5), "pbsv only": sig(8), "TrEMOLO only": sig(13)}   # #9b3441, #e6a2a6, #2b9b81
CALLER_JOINT = sig(9)        # pbsv joint only (low support), frequency histograms   #aa7aa1
# novel SVs by type (Fig 1e): TE calls first, then non-TE SVs by pbsv type
SV_COLORS = {"TE insertion (pbsv)": sig(6), "TE insertion (TrEMOLO only)": sig(13), "TE deletion": sig(7),
             "INS": sig(1), "DEL": sig(14), "DUP": sig(3), "INV": sig(11), "BND": "#7f7f7f", "other": "#bdbdbd"}
# population vs single colony (Fig 1f, g)
POPSC_COLORS = {"population": sig(8), "shared": sig(10), "single colony": sig(13)}

# strain names as displayed in figures and tables (source data keep the pipeline names)
STRAIN_LABELS = {"3D7": "ST99CH_3D7", "IR0126B": "IR01_26b", "IR0148B": "IR01_48b"}


def strain_label(s):
    """Display name of a strain (3D7 -> ST99CH_3D7, IR0126B -> IR01_26b, IR0148B -> IR01_48b; others unchanged)."""
    return STRAIN_LABELS.get(s, s)

# fam_1058 and its passengers (Fig 2); everything else = "other"
FAMILY_COLORS = {"fam_1058": sig(10), "fam_148": sig(13), "fam_164": sig(14), "fam_1222": "#5a7d2a",   # passengers = greens
                 "other": "#bdbdbd"}
# RNA groups (Fig 2f-h): pilot = fam_1058 copies, passenger = fam_148/164/1222 copies, other TEs
RNA_GROUP_COLORS = {"pilot": sig(10), "passenger": sig(13), "other TEs": "#bdbdbd"}
COL_PILOT_MARK = sig(10)     # diamonds for the pilot copies (Fig 2h) = pilot colour