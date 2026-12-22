"""Accessible, self-contained HTML for aggregate audit results."""
from html import escape


STYLE = """
* {box-sizing:border-box}
body {margin:0;background:#f1f5f6;color:#162e3e;font:16px/1.47 system-ui,sans-serif;
      font-variant-numeric:tabular-nums}
main {max-width:1040px;margin:28px auto;padding:0 20px}
article {background:white;border:1px solid #d4dfe3;border-radius:16px;overflow:hidden}
header,section,footer {padding:22px 32px}
header {color:white;background:#14344a;border-top:6px solid #65dfc8}
.brand,.tag {font-weight:750;text-transform:uppercase;letter-spacing:.13em;font-size:.78rem}
.brand {color:#9ce9de}
h1,h2,p {margin:0}
h1 {font-size:clamp(1.5rem,4vw,2rem);line-height:1.22;letter-spacing:-.025em;margin-top:5px}
h2 {font-size:1.13rem;margin-bottom:8px}
p + p {margin-top:.6em}
section + section,footer {border-top:1px solid #d4dfe3}
.outcome {display:flex;align-items:center;gap:14px;flex-wrap:wrap}
.tag {padding:6px 12px;border-radius:5px;border:1px solid currentColor}
.MEETS {color:#075a4d;background:#e0f7ee}
.BELOW {color:#8d2334;background:#fff0ef}
.UNRESOLVED {color:#714200;background:#fff5d8}
.cards {display:grid;grid-template-columns:1.35fr 1fr 1fr;gap:12px;margin:18px 0}
.cards div {padding:12px 16px;border:1px solid #d7e2e6;border-radius:10px}
.cards div:first-child {background:#eaf6f5;border-color:#bfdeda}
small,.note,footer {color:#405d6c;font-size:.88rem}
small {font-weight:650;display:block}
b {display:block;font-size:clamp(1.6rem,4vw,2.05rem);line-height:1.2;letter-spacing:-.02em;
   margin:4px 0;overflow-wrap:anywhere}
.track {height:15px;position:relative;background:#dbe5ea;border-radius:3px}
.track span {position:absolute;top:0;left:0;height:100%}
.range {background:repeating-linear-gradient(115deg,#abdcd4 0 4px,#317d79 4px 6px)}
.lower {background:#08766a;border-radius:3px}
.track i {position:absolute;top:-5px;border-left:3px solid #102638;height:25px;
          box-shadow:0 0 0 1px white;transform:translateX(-1px)}
.scale {display:flex;justify-content:space-between;gap:8px;padding-top:6px;
        text-align:center;color:#405d6c;font-size:.8rem}
.scroll {overflow:auto}
table {width:100%;border-collapse:collapse;font-size:.95rem;white-space:nowrap}
th,td {padding:8px 12px;border-bottom:1px solid #dbe5eb;text-align:right}
thead th {background:#edf4f7;font-size:.85rem}
th:first-child {text-align:left;white-space:normal;overflow-wrap:anywhere}
.scroll + p {margin-top:9px}
.two {display:grid;grid-template-columns:1fr 1fr;gap:28px}
footer {background:#f7fafb}
@media(max-width:680px){
  main {margin:0;padding:0}
  article {border:0;border-radius:0}
  header,section,footer {padding:18px}
  .cards {grid-template-columns:1fr 1fr}
  .cards div:first-child {grid-column:span 2}
  .two {grid-template-columns:1fr;gap:18px}
  th,td {padding:8px}
}
@media print {
  @page {margin:12mm}
  body {font-size:10pt;background:white;print-color-adjust:exact}
  main {margin:0;padding:0}
  article {border:0;overflow:visible}
  header,section,footer {padding:10px 14px}
  header,.brand {background:white;color:#14344a}
  h1 {font-size:19pt}
  h2 {font-size:12pt}
  b {font-size:17pt}
  .cards {margin:10px 0}
  .cards div {padding:8px}
  small,.note,footer,table {font-size:9pt}
  .two,.cards,tr,footer {break-inside:avoid}
  .scroll {overflow:visible}
}
"""


def _linkage(result):
    if len(result["hops"]) != 2:
        return ""
    first = result["first_ambiguous_budget"]
    if first is None:
        detail = "No allowed permutation makes this decision ambiguous."
    elif first == 0:
        detail = "0 rows. Evidence is already insufficient with the original matching."
    else:
        detail = f"{first:,} rows. At that allowance, both outcomes become possible."
    return f"""<section><h2>How much does matching matter?</h2>
<p>Allowed reassignments <strong>{result['max_moved']:,}</strong>.
First ambiguity budget <strong>{detail}</strong></p>
<p class="note">The model can permute second-hop assignments within this roster, preserving
each hop’s totals. A swap moves two rows. This tests sensitivity to matching errors.
It does not estimate how often they occur.</p></section>"""


def render_html(result):
    """Render only audit output. The original CSV rows are never required."""
    status = result["decision"]
    n, need = result["requests"], result["required"]
    low, high = result["lower"], result["upper"]
    target = escape(result["target_pct"])
    title, action = {
        "MEETS": ("The lower bound reaches the requirement.",
                  "Check that the roster is complete and identifiers agree across collectors. "
                  "Repeat after connection pools turn over and compare equivalent traffic windows."),
        "BELOW": ("Even the upper bound falls short.",
                  "Review hops with other groups or no fresh share. Check policy rollout and "
                  "connection reuse, then measure a new window after the change."),
        "UNRESOLVED": ("The evidence allows both outcomes.",
                       "Reconcile missing observations and validate the request join. "
                       "Collect evidence from the current handshake before deciding on rollout.")
    }[status]
    rows = "".join(
        f'<tr><th scope="row">{escape(hop)}</th>' +
        "".join(f"<td>{values[key]:,}</td>" for key in ("hybrid", "other", "unknown", "missing")) +
        "</tr>" for hop, values in result["hops"].items())
    trust = ("Reported groups were accepted for classification. Check whether a reused "
             "session could carry a label from an earlier exchange." if result["trust_reported"]
             else "Reported groups remain unknown. A label alone cannot establish a fresh exchange.")
    percent = (f"{low/n:.2%}" if low == high else f"{low/n:.2%} – {high/n:.2%}")
    interval = f"{low:,}" if low == high else f"{low:,} – {high:,}"
    count = len(result["hops"])
    return f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'">
<title>{status} | TLS migration audit</title>
<style>{STYLE}</style></head>
<body><main><article>
<header><div class="brand">TLS migration audit</div>
<h1>Hybrid key exchange coverage</h1></header>
<section aria-label="Decision">
<div class="outcome"><span class="tag {status}">{status}</span><strong>{title}</strong></div>
<div class="cards">
<div><small>Qualifying requests</small><b>{interval}</b>{percent}</div>
<div><small>Required count</small><b>{need:,}</b>Target {target}%</div>
<div><small>Roster size</small><b>{n:,}</b>{count} required {'hop' if count == 1 else 'hops'}</div>
</div>
<div aria-hidden="true">
<div class="track">
<span class="range" style="width:{high/n:.6%}"></span>
<span class="lower" style="width:{low/n:.6%}"></span>
<i style="left:{need/n:.6%}"></i></div>
<div class="scale"><span>0</span><span>Solid to minimum · Stripes to maximum · Line at required count</span>
<span>{n:,}</span></div></div>
<p class="note">A request qualifies when every required hop uses a recognized hybrid group.
The bounds cover possible counts under the assumptions below. Percentages are rounded for
display. The decision uses the exact count requirement.</p>
</section>
<section><h2 id="hops">Requests by hop</h2>
<div class="scroll" role="region" aria-labelledby="hops" tabindex="0">
<table aria-labelledby="hops"><thead><tr>
<th scope="col">Hop</th><th scope="col">Hybrid</th><th scope="col">Other</th>
<th scope="col">Unknown</th><th scope="col">Of which missing</th></tr></thead>
<tbody>{rows}</tbody></table></div>
<p class="note">Other includes recognized alternative groups and confirmed absence of a fresh share.
Unknown includes missing rows. Every hop uses the same roster.</p></section>
{_linkage(result)}
<section class="two">
<div><h2>Next action</h2><p>{action}</p></div>
<div><h2>Evidence policy</h2><p>{trust} Unrecognized groups remain unknown.</p></div>
</section>
<footer><strong>Scope.</strong> The roster must contain every in-scope request exactly once.
Each request must traverse each required hop once. Verify identifier integrity, telemetry
provenance and traffic scope separately. These counts do not certify overall TLS security.</footer>
</article></main></body></html>
"""
