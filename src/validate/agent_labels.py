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

# index: (antibacterial, hemolytic)
LABELS = {
    1:  ("positive", "negative"),
    2:  ("positive", "negative"),
    3:  ("unlabelled", "unlabelled"),
    4:  ("unlabelled", "unlabelled"),
    5:  ("unlabelled", "unlabelled"),
    6:  ("unlabelled", "unlabelled"),
    7:  ("unlabelled", "positive"),
    8:  ("unlabelled", "positive"),
    9:  ("unlabelled", "unlabelled"),
    10: ("positive", "negative"),
    11: ("positive", "unlabelled"),
    12: ("unlabelled", "unlabelled"),
    13: ("positive", "unlabelled"),
    14: ("positive", "negative"),
    15: ("unlabelled", "unlabelled"),
    16: ("positive", "negative"),
    17: ("positive", "negative"),
    18: ("positive", "positive"),
    19: ("positive", "negative"),
    20: ("positive", "negative"),
    21: ("positive", "negative"),
    22: ("unlabelled", "unlabelled"),
    23: ("positive", "negative"),
    24: ("positive", "negative"),
    25: ("unlabelled", "unlabelled"),
    26: ("positive", "unlabelled"),
    27: ("positive", "unlabelled"),
    28: ("positive", "unlabelled"),
    29: ("positive", "unlabelled"),
    30: ("positive", "negative"),
    31: ("positive", "positive"),
    32: ("positive", "positive"),
    33: ("positive", "positive"),
    34: ("positive", "unlabelled"),
    35: ("positive", "unlabelled"),
    36: ("positive", "unlabelled"),
    37: ("positive", "positive"),
    38: ("positive", "unlabelled"),
    39: ("positive", "unlabelled"),
    40: ("positive", "negative"),
    41: ("unlabelled", "unlabelled"),
    42: ("unlabelled", "unlabelled"),
    43: ("unlabelled", "unlabelled"),
    44: ("positive", "unlabelled"),
    45: ("positive", "positive"),
    46: ("positive", "negative"),
    47: ("unlabelled", "positive"),
    48: ("negative", "unlabelled"),
    49: ("positive", "negative"),
    50: ("positive", "negative"),
    51: ("positive", "negative"),
    52: ("positive", "positive"),
    53: ("positive", "negative"),
    54: ("positive", "positive"),
    55: ("positive", "positive"),
    56: ("positive", "negative"),
    57: ("positive", "negative"),
    58: ("negative", "negative"),
    59: ("negative", "negative"),
    60: ("positive", "negative"),
    61: ("positive", "negative"),
    62: ("negative", "unlabelled"),
    63: ("unlabelled", "unlabelled"),
    64: ("positive", "negative"),
    65: ("positive", "negative"),
    66: ("negative", "unlabelled"),
    67: ("positive", "negative"),
    68: ("positive", "positive"),
    69: ("positive", "positive"),
    70: ("positive", "unlabelled"),
    71: ("positive", "unlabelled"),
    72: ("positive", "unlabelled"),
    73: ("positive", "unlabelled"),
    74: ("positive", "unlabelled"),
    75: ("positive", "negative"),
    76: ("positive", "negative"),
    77: ("positive", "negative"),
    78: ("positive", "negative"),
    79: ("positive", "negative"),
    80: ("positive", "negative"),
    81: ("positive", "negative"),
    82: ("positive", "positive"),
    83: ("positive", "unlabelled"),
    84: ("positive", "unlabelled"),
    85: ("positive", "unlabelled"),
    86: ("positive", "unlabelled"),
    87: ("positive", "positive"),
    88: ("positive", "unlabelled"),
    89: ("positive", "unlabelled"),
    90: ("positive", "unlabelled"),
    91: ("positive", "unlabelled"),
    92: ("unlabelled", "unlabelled"),
    93: ("unlabelled", "unlabelled"),
    94: ("unlabelled", "positive"),
    95: ("positive", "unlabelled"),
    96: ("unlabelled", "unlabelled"),
    97: ("unlabelled", "unlabelled"),
    98: ("positive", "unlabelled"),
    99: ("unlabelled", "unlabelled"),
    100: ("unlabelled", "unlabelled"),
    101: ("unlabelled", "unlabelled"),
}
