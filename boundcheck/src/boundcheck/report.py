from __future__ import annotations


def pct(x, nd=1):
    """A rate as a percentage that never rounds a non-total to 100.0% (or a non-zero to 0.0%)."""
    t = f"{x:.{nd}%}"
    if (x < 1 and t == f"{1:.{nd}%}") or (x > 0 and t == f"{0:.{nd}%}"):
        t = f"{x:.{nd + 1}%}"
    return t


def window_table(name, scope, windows):
    lines = [f"{'source':32s}{'window':>9s}{'n':>8s}{'match':>8s}{'rate':>9s}{'null':>8s}{'p97.5':>8s}   scope"]
    for i, (t, w) in enumerate(windows.items()):
        lines.append(f"{(name if i == 0 else '')[:32]:32s}{'±' + pct(float(t)):>9s}{w['n']:8d}{w['matches']:8d}"
                     f"{pct(w['rate']):>9s}{pct(w['null_rate_mean']):>8s}{pct(w['null_rate_p97.5']):>8s}   "
                     f"{scope if i == 0 else ''}")
    return "\n".join(lines)
