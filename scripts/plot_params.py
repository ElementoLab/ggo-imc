"""Single source of truth for categorical colors/orders in all ggo-imc figures.

Import from every figure script; never define category colors inline. Add new categories here.
"""
# Histology / stage (Normal = adjacent normal lung). Same colors in boxplots, bars, PCA, annotation tracks.
STAGE_ORDER = ["N", "AIS", "MIA", "IAC"]
STAGE_COLORS = {"N": "#4C78A8", "AIS": "#EFEF97", "MIA": "#F48C0F", "IAC": "#CE1000"}
HISTOLOGY_COLORS = {k: STAGE_COLORS[k] for k in ["AIS", "MIA", "IAC"]}

# Radiologic class
RADIO_ORDER = ["PNS", "PS", "S"]
RADIO_COLORS = {"PNS": "#C8C8C8", "PS": "#999999", "S": "#666666"}

# Patient groups (k-means, k=4). Group 2 (n=3) is exploratory.
GROUP_ORDER = ["Group1", "Group2", "Group3", "Group4"]
GROUP_COLORS = {"Group1": "#7BA382", "Group2": "#17A2B8", "Group3": "#8E44AD", "Group4": "#2A363B"}  # none resembles stage colors
GROUP_TEXT_COLORS = {"Group1": "#4F7F58", "Group2": "#0E7C8C", "Group3": "#6C3483", "Group4": "#2A363B"}  # darker, for text on white

# Annotation tracks
MUT_WT = "#E0E0E0"
MUT_COLORS = {"EGFR": "#10103C", "KRAS": "#A9C7F5", "RBM10": "#3B3BD6", "TP53": "#F8E27A"}
SMOKING_COLORS = {"Never": "#C8C8C8", "Former smokes": "#A08C7C", "Current smokes": "#6E5440"}
SEX_COLORS = {"F": "#D6A6C0", "M": "#78A6D0", "Male": "#78A6D0"}
RACE_COLORS = {"White": "#FFDDE1", "Asian": "#FBE5A8", "Black / African American": "#9A5210", "Other": "#222222", "Unknown": "#A0A0A0"}

# Panels
PANEL_COLORS = {"G": "#6A5ACD", "H": "#20B2AA"}

# Epithelial phenotypes (Fig. 3c-d)
EPI_PHENOTYPE_COLORS = {"PanCK+": "#5E4FA2", "RAGE+": "#8C6D31", "PanCK+SFTPC+": "#E7298A"}  # deliberately not stage colors

# Imaging markers shown in composites (use the same marker->color in every IMC image panel and say so in the legend)
MARKER_COLORS = {"PanCK": "#FF0000", "Vimentin": "#00CC00", "aSMA": "#FFFF00", "CD3": "#00CCCC", "CD20": "#FFFFFF", "CD163": "#FF00FF",
                 "RAGE": "#0000FF", "SFTPC": "#00CC00"}  # RAGE blue / PanCK red: Fig. 3e is channel-swapped to match Fig. 3f

# T-cell lineages in scatter plots (deliberately NOT stage colors)
TCELL_COLORS = {"CD4 T": "#6A3D9A", "CD8 T": "#1B9E77", "Treg": "#444444"}

# Backward-compatible alias used by older scripts
PALETTES = {"stage": STAGE_COLORS}
