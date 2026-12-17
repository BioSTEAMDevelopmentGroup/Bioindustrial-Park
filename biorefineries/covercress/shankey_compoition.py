#!/usr/bin/env python3
"""
HEFA Sankey — Guest/CABBI, live % from system_agile_alkaline.

• H2 → HDO and H2 → hydrocracking
• Hydrocracking = own colored vertical bar (like HDO)
• Products split from a later hub (no label override on HCK)
• Arial 18 bold for PPT
"""
from __future__ import annotations

from pathlib import Path

import plotly.graph_objects as go
import plotly.io as pio

from biorefineries.covercress.system_agile_alkaline import u, s

OUT = Path(__file__).resolve().parents[2] / "covercress" / "manuscript_figures"
OUT.mkdir(parents=True, exist_ok=True)

TAG_IDS = ("OOO", "LLL", "LnLnLn", "SSS", "PPP")

# PPT-clear typography
FONT_PT = 18
FONT = dict(family="Arial", size=FONT_PT, color="#403a48")
FONT_BOLD = dict(family="Arial", size=FONT_PT, color="#403a48")

C = {
    "oil": "rgba(178, 224, 229, 0.75)",
    "h2": "rgba(130, 207, 208, 0.70)",
    "hck_link": "rgba(252, 184, 19, 0.55)",
    "saf": "rgba(0, 127, 61, 0.70)",
    "diesel": "rgba(252, 184, 19, 0.65)",
    "naphtha": "rgba(152, 135, 110, 0.55)",
    "propane": "rgba(59, 164, 89, 0.55)",
    "water": "rgba(178, 224, 229, 0.55)",
    "co2": "rgba(225, 222, 218, 0.75)",
    # node (vertical bar) fills — HCK distinct like HDO column
    "bar": "rgba(64, 58, 72, 0.40)",
    "bar_hdo": "rgba(0, 169, 150, 0.55)",      # teal
    "bar_decarb": "rgba(26, 132, 118, 0.50)",  # teal_green
    "bar_hck": "rgba(252, 184, 19, 0.70)",     # orange — clear HCK bar
    "bar_hub": "rgba(64, 58, 72, 0.25)",
}


def _tag_mass(st) -> float:
    return float(sum(float(st.imass[i]) for i in TAG_IDS))


def _h2_in_unit(unit) -> float:
    best = 0.0
    for st in unit.ins:
        if st is None:
            continue
        try:
            m = float(st.imass["Hydrogen"])
        except Exception:
            continue
        if m > best:
            best = m
    return best


def hefa_flows_from_system() -> dict[str, float]:
    oil = _tag_mass(u.R301.ins[0])
    if oil < 1e-9:
        oil = _tag_mass(u.HX301.outs[1])

    try:
        h2_makeup = float(s.hydrogen_fresh.imass["Hydrogen"])
    except Exception:
        h2_makeup = 0.0

    h2_hdo_in = _h2_in_unit(u.R301)
    h2_hck_in = _h2_in_unit(u.R302)
    h2_rx_tot = h2_hdo_in + h2_hck_in

    if h2_makeup > 1e-9 and h2_rx_tot > 1e-9:
        frac_hdo = h2_hdo_in / h2_rx_tot
        h2_hdo = h2_makeup * frac_hdo
        h2_hck = h2_makeup * (1.0 - frac_hdo)
        h2_tot = h2_makeup
    else:
        h2_hdo, h2_hck, h2_tot = h2_hdo_in, h2_hck_in, h2_rx_tot

    leaving = [u.S304.outs[0], u.F306.outs[0], u.F302.outs[1], u.S305.outs[0]]
    water = sum(float(st.imass["Water"]) for st in leaving)
    co2 = sum(float(st.imass["CO2"]) + float(st.imass["CO"]) for st in leaving)

    return {
        "oil": oil,
        "h2_tot": h2_tot,
        "h2_hdo": h2_hdo,
        "h2_hck": h2_hck,
        "saf": float(s.SAF.F_mass),
        "diesel": float(s.green_diesel.F_mass),
        "naphtha": float(s.naphtha_product.F_mass),
        "propane": float(s.propane.F_mass),
        "water": water,
        "co2": co2,
    }


def build_sankey(f: dict[str, float]):
    basis = f["oil"] + f["h2_tot"]
    if basis <= 0:
        raise RuntimeError("Oil+H2 basis is 0 — simulate CoverCress mode first.")

    def pct(m: float) -> float:
        return 100.0 * m / basis

    to_hck = max(f["oil"] - f["water"] - f["co2"], 0.0)
    fuels = f["saf"] + f["diesel"] + f["naphtha"] + f["propane"]

    # Node index map
    # 0 oil, 1 H2,
    # 2 HDO bar, 3 decarb bar, 4 HCK bar (OWN COLUMN),
    # 5 hub (thin; only to hold product split off the HCK bar),
    # 6 SAF, 7 diesel, 8 naphtha, 9 propane, 10 water, 11 CO2
    labels = [
        f"Oil substrate\n{pct(f['oil']):.1f}%",
        f"Hydrogen\n{pct(f['h2_tot']):.1f}%",
        "Hydrodeoxygenation",                      # no "(hydrogenation)"
        "Decarbonylation /<br>decarboxylation",   # ← two lines, no overlap
    "Hydrocracking /<br>isomerization",        # label sits on its own bar
        "",                                        # silent hub
        f"SAF\n{pct(f['saf']):.1f}%",
        f"Green diesel\n{pct(f['diesel']):.1f}%",
        f"Naphtha\n{pct(f['naphtha']):.1f}%",
        f"Propane / LPG\n{pct(f['propane']):.1f}%",
        f"Water\n{pct(f['water']):.1f}%",
        f"CO₂ / CO\n{pct(f['co2']):.1f}%",
    ]

    # Fixed columns: HCK alone at x=0.58; hub 0.72; products 0.92
    node_x = [
        0.00, 0.00,   # feeds
        0.20,         # HDO
        0.38,         # decarb
        0.56,         # HCK  ← separate vertical bar
        0.72,         # hub (no label clutter on HCK)
        0.92, 0.92, 0.92, 0.92, 0.92, 0.92,
    ]
    node_y = [
        0.22, 0.78,   # oil, H2
        0.32,         # HDO
        0.32,         # decarb
        0.38,         # HCK centered
        0.38,         # hub
        0.06, 0.24, 0.42, 0.60, 0.78, 0.92,
    ]
    node_color = [
        C["bar"], C["bar"],
        C["bar_hdo"],
        C["bar_decarb"],
        C["bar_hck"],   # coloured HCK bar (like HDO)
        C["bar_hub"],
        C["bar"], C["bar"], C["bar"], C["bar"], C["bar"], C["bar"],
    ]

    # Links: HCK gets ONE thick exit → hub, then hub → products
    source = [0, 1, 1, 2, 3, 3, 3, 4, 5, 5, 5, 5]
    target = [2, 2, 4, 3, 4, 10, 11, 5, 6, 7, 8, 9]
    value = [
        f["oil"],        # oil → HDO
        f["h2_hdo"],     # H2 → HDO
        f["h2_hck"],     # H2 → HCK
        f["oil"],        # HDO → decarb
        to_hck,          # decarb → HCK
        f["water"],      # decarb → water
        f["co2"],        # decarb → CO2
        max(fuels, to_hck + f["h2_hck"]),  # HCK → hub (single clean ribbon)
        f["saf"],
        f["diesel"],
        f["naphtha"],
        f["propane"],
    ]
    # Prefer exact fuel sum for hub→products mass continuity
    value[7] = fuels if fuels > 1e-9 else value[7]

    link_color = [
        C["oil"], C["h2"], C["h2"], C["oil"], C["hck_link"],
        C["water"], C["co2"],
        C["hck_link"],
        C["saf"], C["diesel"], C["naphtha"], C["propane"],
    ]

    triples = [
        (s_, t_, v_, c_)
        for s_, t_, v_, c_ in zip(source, target, value, link_color)
        if v_ > 1e-9
    ]
    source, target, value, link_color = map(list, zip(*triples))

    fig = go.Figure(
        data=[
            go.Sankey(
                arrangement="fixed",
                node=dict(
                    pad=32,
                    thickness=40,  # thick vertical bars (HDO / HCK)
                    line=dict(color="#403a48", width=1.0),
                    label=labels,
                    color=node_color,
                    x=node_x,
                    y=node_y,
                    hovertemplate="%{label}<extra></extra>",
                ),
                link=dict(
                    source=source,
                    target=target,
                    value=value,
                    color=link_color,
                    hovertemplate=(
                        "%{source.label} → %{target.label}"
                        "<br>%{value:.2f} kg/h<extra></extra>"
                    ),
                ),
                textfont=dict(family="Arial", size=FONT_PT, color="#403a48"),
            )
        ]
    )

    # Plotly node labels aren't true "bold"; approximate with heavy weight via HTML title + large size
    fig.update_layout(
        title=dict(
            text="<b>HEFA pathway — H₂ to HDO and hydrocracking</b>",
            font=dict(family="Arial", size=20, color="#403a48"),
            x=0.02,
            xanchor="left",
        ),
        font=FONT,
        width=1500,
        height=780,
        margin=dict(l=40, r=50, t=80, b=80),
        paper_bgcolor="white",
        plot_bgcolor="white",
        annotations=[
            dict(
                text=(
                    f"<b>Basis</b> = oil TAG into R301 + H₂ makeup = {basis:.1f} kg/h. "
                    f"H₂ → HDO {pct(f['h2_hdo']):.1f}% · H₂ → HCK {pct(f['h2_hck']):.1f}% of basis. "
                    "Orange bar = hydrocracking/isomerization. Protein excluded."
                ),
                xref="paper",
                yref="paper",
                x=0.5,
                y=-0.025,
                showarrow=False,
                xanchor="center",
                font=dict(family="Arial", size=14, color="#98876e"),
            )
        ],
    )

    # Force bold-looking labels via SVG text-font (Plotly respects family/size;
    # for true bold in export, use kaleido PNG and optional CSS in HTML)
    fig.update_traces(
        textfont=dict(family="Arial Black, Arial", size=FONT_PT, color="#403a48"),
        selector=dict(type="sankey"),
    )
    return fig


def main():
    flows = hefa_flows_from_system()
    basis = flows["oil"] + flows["h2_tot"]
    print("HEFA flows [kg/h]")
    for k, v in flows.items():
        print(f"  {k:10s} {v:10.3f}  ({100 * v / basis:6.2f}%)")

    fig = build_sankey(flows)
    html = OUT / "hefa_sankey_guest.html"
    png = OUT / "hefa_sankey_guest.png"

    # Inject bold CSS for browser/PPT screenshot from HTML
    fig.write_html(
        str(html),
        include_plotlyjs=True,
        full_html=True,
        config={"toImageButtonOptions": {"format": "png", "scale": 3}},
    )
    # Patch bold into saved HTML (Plotly sankey text)
    html_text = html.read_text(encoding="utf-8")
    if "<head>" in html_text:
        html_text = html_text.replace(
            "<head>",
            "<head><style>"
            ".sankey text, .sankey-node text, text {"
            "font-family: Arial, sans-serif !important;"
            "font-size: 18px !important;"
            "font-weight: 700 !important;"
            "}"
            "</style>",
            1,
        )
        html.write_text(html_text, encoding="utf-8")

    try:
        fig.write_image(str(png), scale=3, width=1500, height=780)
        print(f"wrote {png}")
    except Exception as e:
        print(f"PNG skipped ({e}) — use HTML camera icon (scale 3) for PPT")
    print(f"wrote {html}")

    pio.renderers.default = "browser"
    fig.show()


if __name__ == "__main__":
    main()