"""SECOND OPINION labels for the blind DRAMP sample — NOT ground truth.

These were assigned by the agent from the raw text. They are deliberately kept
out of the scoring path: a parser scored against labels produced by the same
process that wrote the parser measures self-consistency, not correctness.

Ground truth is the human-filled CSV at `logs/dramp_label_sheet.csv`, read by
`score_dramp.py`. This file is used only for the three-way agreement table
(human vs agent vs parser), where a human/agent disagreement is itself
informative: it marks records where the labelling rule is genuinely ambiguous
rather than where the parser is simply wrong.


Labelling rules applied (fixed before labelling, applied uniformly):

ANTIBACTERIAL
  positive   : DRAMP asserts an antibacterial/antimicrobial activity term.
               "Antimicrobial" alone counts — it is an activity claim in the
               antibacterial family and DRAMP uses it as the parent term.
  negative   : DRAMP asserts absence ("Non-antibacterial", "Non-antimicrobial").
  unlabelled : silent, "Not found", "Unknown", or the only claims are in a
               different family (anticancer, insecticidal, antiviral-only,
               candidacidal).

HEMOLYTIC
  positive   : reaches >=50% lysis at some tested dose, OR quotes a numeric
               HC50 / MHC / LC50 / HD50 / EC50 potency value, OR states
               hemolytic activity in words.
  negative   : explicitly denies hemolysis, or peaks below 50% lysis, or gives
               a ">X" bound meaning the endpoint was never reached.
  unlabelled : "No hemolysis information found", "Not available", or silent.
               NOTE index 48 says "No hemolytic activity information found" —
               that is an absence of INFORMATION, so unlabelled, not negative.
"""

# Keyed by DRAMP_ID, not by row index: the sample was later extended with
# cytotoxic strata, which shifted every index. Ids are stable, indices are not.
# Cytotoxic is deliberately absent here — these labels predate that axis.
LABELS_BY_ID = {
    "DRAMP00068": ("positive", "negative"),
    "DRAMP00175": ("positive", "negative"),
    "DRAMP00297": ("unlabelled", "unlabelled"),
    "DRAMP00351": ("unlabelled", "unlabelled"),
    "DRAMP00464": ("unlabelled", "unlabelled"),
    "DRAMP00776": ("unlabelled", "unlabelled"),
    "DRAMP00789": ("unlabelled", "positive"),
    "DRAMP00805": ("unlabelled", "positive"),
    "DRAMP00842": ("unlabelled", "unlabelled"),
    "DRAMP00926": ("positive", "negative"),
    "DRAMP00958": ("positive", "unlabelled"),
    "DRAMP00963": ("unlabelled", "unlabelled"),
    "DRAMP01006": ("positive", "unlabelled"),
    "DRAMP01196": ("positive", "negative"),
    "DRAMP01240": ("unlabelled", "unlabelled"),
    "DRAMP01379": ("positive", "negative"),
    "DRAMP01731": ("positive", "negative"),
    "DRAMP01789": ("positive", "positive"),
    "DRAMP02044": ("positive", "negative"),
    "DRAMP02067": ("positive", "negative"),
    "DRAMP02071": ("positive", "negative"),
    "DRAMP02170": ("unlabelled", "unlabelled"),
    "DRAMP02374": ("positive", "negative"),
    "DRAMP02497": ("positive", "negative"),
    "DRAMP02517": ("unlabelled", "unlabelled"),
    "DRAMP02560": ("positive", "unlabelled"),
    "DRAMP02568": ("positive", "unlabelled"),
    "DRAMP02836": ("positive", "unlabelled"),
    "DRAMP02917": ("positive", "unlabelled"),
    "DRAMP03018": ("positive", "negative"),
    "DRAMP03024": ("positive", "positive"),
    "DRAMP03217": ("positive", "positive"),
    "DRAMP03236": ("positive", "positive"),
    "DRAMP03286": ("positive", "unlabelled"),
    "DRAMP03385": ("positive", "unlabelled"),
    "DRAMP03563": ("positive", "unlabelled"),
    "DRAMP03741": ("positive", "positive"),
    "DRAMP04119": ("positive", "unlabelled"),
    "DRAMP04146": ("positive", "unlabelled"),
    "DRAMP04530": ("positive", "negative"),
    "DRAMP18144": ("unlabelled", "unlabelled"),
    "DRAMP18149": ("unlabelled", "unlabelled"),
    "DRAMP18298": ("unlabelled", "unlabelled"),
    "DRAMP18319": ("positive", "unlabelled"),
    "DRAMP18493": ("positive", "positive"),
    "DRAMP20800": ("positive", "negative"),
    "DRAMP20836": ("unlabelled", "positive"),
    "DRAMP20840": ("negative", "unlabelled"),
    "DRAMP20847": ("positive", "negative"),
    "DRAMP20849": ("positive", "negative"),
    "DRAMP20887": ("positive", "negative"),
    "DRAMP20947": ("positive", "positive"),
    "DRAMP21035": ("positive", "negative"),
    "DRAMP21098": ("positive", "positive"),
    "DRAMP21110": ("positive", "positive"),
    "DRAMP21210": ("positive", "negative"),
    "DRAMP21401": ("positive", "negative"),
    "DRAMP21612": ("negative", "negative"),
    "DRAMP21614": ("negative", "negative"),
    "DRAMP21633": ("positive", "negative"),
    "DRAMP21635": ("positive", "negative"),
    "DRAMP29003": ("negative", "unlabelled"),
    "DRAMP29006": ("unlabelled", "unlabelled"),
    "DRAMP29068": ("positive", "negative"),
    "DRAMP29076": ("positive", "negative"),
    "DRAMP29086": ("negative", "unlabelled"),
    "DRAMP29100": ("positive", "negative"),
    "DRAMP29104": ("positive", "positive"),
    "DRAMP29134": ("positive", "positive"),
    "DRAMP30252": ("positive", "unlabelled"),
    "DRAMP30788": ("positive", "unlabelled"),
    "DRAMP30973": ("positive", "unlabelled"),
    "DRAMP31076": ("positive", "unlabelled"),
    "DRAMP31589": ("positive", "unlabelled"),
    "DRAMP31764": ("positive", "negative"),
    "DRAMP31883": ("positive", "negative"),
    "DRAMP31918": ("positive", "negative"),
    "DRAMP31959": ("positive", "negative"),
    "DRAMP31960": ("positive", "negative"),
    "DRAMP31969": ("positive", "negative"),
    "DRAMP31974": ("positive", "negative"),
    "DRAMP32262": ("positive", "positive"),
    "DRAMP32811": ("positive", "unlabelled"),
    "DRAMP32839": ("positive", "unlabelled"),
    "DRAMP33252": ("positive", "unlabelled"),
    "DRAMP34209": ("positive", "unlabelled"),
    "DRAMP34421": ("positive", "positive"),
    "DRAMP34540": ("positive", "unlabelled"),
    "DRAMP35171": ("positive", "unlabelled"),
    "DRAMP35694": ("positive", "unlabelled"),
    "DRAMP35773": ("positive", "unlabelled"),
    "DRAMP37401": ("unlabelled", "unlabelled"),
    "DRAMP37419": ("unlabelled", "unlabelled"),
    "DRAMP37433": ("unlabelled", "positive"),
    "DRAMP37473": ("positive", "unlabelled"),
    "DRAMP37536": ("unlabelled", "unlabelled"),
    "DRAMP37585": ("unlabelled", "unlabelled"),
    "DRAMP37623": ("positive", "unlabelled"),
    "DRAMP37633": ("unlabelled", "unlabelled"),
    "DRAMP37954": ("unlabelled", "unlabelled"),
    "DRAMP37996": ("unlabelled", "unlabelled"),
}
