"""Create the agile biorefinery Sankey diagram.

Requires: numpy, plotly, and kaleido (for PNG/SVG export).
Run: python agile_biorefinery_sankey.py
"""

import numpy as np
import plotly.graph_objects as go


guest_group_colors = {
    'Light Green': np.array([0.631, 0.820, 0.651]),
    'Medium Green': np.array([0.812, 0.910, 0.824]),
    'Green': np.array([121/255, 191/255, 130/255]),
    'Blue': np.array([96/255, 193/255, 207/255]),
    'Grey': np.array([144/255, 145/255, 142/255]),
    'Red': np.array([237/255, 88/255, 111/255]),
    'Purple': np.array([162/255, 128/255, 185/255]),
    'Orange': np.array([249/255, 143/255, 96/255]),
    'Yellow': np.array([243/255, 195/255, 84/255]),
    'Dark Green': np.array([77/255, 126/255, 83/255]),
    'Dark Blue': np.array([53/255, 118/255, 127/255]),
    'Dark Grey': np.array([78/255, 78/255, 78/255]),
    'Dark Red': np.array([156/255, 75/255, 80/255]),
    'Dark Purple': np.array([76/255, 56/255, 90/255]),
    'Dark Orange': np.array([167/255, 95/255, 62/255]),
    'Dark Yellow': np.array([171/255, 137/255, 55/255]),
}


def hex_color(rgb):
    """Convert an RGB numpy array with values in [0, 1] to a hex color."""
    return '#{:02x}{:02x}{:02x}'.format(*(np.rint(rgb * 255).astype(int)))


# Equal flowrates mean feed shares are proportional to the number of run days.
soybean_days = 200
covercress_days = 60
total_days = soybean_days + covercress_days
soybean_share = 100 * soybean_days / total_days
covercress_share = 100 * covercress_days / total_days
weighted_average_feed_rate = 2598.0
unconverted_material_rate = 1155.788245
unconverted_material_yield = round(100 * unconverted_material_rate / weighted_average_feed_rate, 2)

# Product yields are the reported F_mass values from stream/2598, expressed as % of feed.
products = [
    ('SAF', 8.11, 'Orange', None),
    ('Protein isolate', 19.00, 'Purple', None),
    ('Propane', 1.76, 'Green', None),
    ('Naphtha', 4.24, 'Blue', None),
    ('Green diesel', 3.13, 'Dark Orange', None),
    ('Unconverted biomass to boiler', unconverted_material_yield, 'Dark Green', unconverted_material_rate),
]
displayed_total = sum(yield_of_feed for _, yield_of_feed, _, _ in products)
# Labels show each yield of total feed; link widths are relative to displayed outputs.
products = [(name, yield_of_feed, 100 * yield_of_feed / displayed_total, color, rate)
            for name, yield_of_feed, color, rate in products]

labels = [
    f'Soybean<br>{soybean_share:.2f}% of feed<br>200 run days<br>20% oil · 40% protein',
    f'Covercress<br>{covercress_share:.2f}% of feed<br>60 run days<br>30% oil · 25% protein',
    'Agile biorefinery',
    *[
        (f'{name}<br>{yield_of_feed:.2f}% of feed<br>{rate:,.2f} kg/h'
         if rate is not None else f'{name}<br>{yield_of_feed:.2f}% of feed')
        for name, yield_of_feed, _, _, rate in products
    ],
]

node_colors = [
    hex_color(guest_group_colors['Dark Blue']),
    hex_color(guest_group_colors['Dark Green']),
    hex_color(guest_group_colors['Dark Grey']),
    *[hex_color(guest_group_colors[color]) for _, _, _, color, _ in products],
]
link_colors = [
    'rgba(53, 118, 127, 0.48)',
    'rgba(77, 126, 83, 0.52)',
    'rgba(249, 143, 96, 0.68)',
    'rgba(162, 128, 185, 0.65)',
    'rgba(121, 191, 130, 0.68)',
    'rgba(96, 193, 207, 0.68)',
    'rgba(167, 95, 62, 0.68)',
    'rgba(77, 126, 83, 0.68)',
]

# Node indices: soybean=0, covercress=1, facility=2, products/residual=3..8.
sources = [0, 1] + [2] * len(products)
targets = [2, 2] + list(range(3, 3 + len(products)))
values = [soybean_share, covercress_share] + [share for _, _, share, _, _ in products]

fig = go.Figure(go.Sankey(
    arrangement='fixed',
    valueformat='.2f',
    valuesuffix='%',
    node=dict(
        pad=18,
        thickness=18,
        line=dict(color='rgba(35, 55, 70, 0.25)', width=0.5),
        label=labels,
        color=node_colors,
        x=[0.02, 0.02, 0.49, 0.87, 0.87, 0.87, 0.87, 0.87, 0.87],
        y=[0.25, 0.72, 0.43, 0.08, 0.22, 0.38, 0.52, 0.68, 0.84],
        hovertemplate='%{label}<extra></extra>',
    ),
    link=dict(
        source=sources,
        target=targets,
        value=values,
        color=link_colors,
        hovertemplate='%{source.label} → %{target.label}<br>%{value:.2f}% ribbon share<extra></extra>',
    ),
))

fig.update_layout(
    title=dict(
        text=(
            'Agile biorefinery'
            '<br><sup>Product yields are % of feed · output widths scaled to displayed flows (80.73%)</sup>'
        ),
        x=0.03,
        xanchor='left',
    ),
    font=dict(family='Arial, sans-serif', size=13, color='#17324d'),
    paper_bgcolor='white',
    plot_bgcolor='white',
    width=1500,
    height=850,
    margin=dict(l=35, r=35, t=110, b=100),
    annotations=[
        dict(
            x=0.02, y=1.04, xref='paper', yref='paper', showarrow=False,
            text='<b>FEEDSTOCKS</b>', font=dict(size=12, color='#657789'), xanchor='left',
        ),
        dict(
            x=0.49, y=1.04, xref='paper', yref='paper', showarrow=False,
            text='<b>FACILITY</b>', font=dict(size=12, color='#657789'), xanchor='left',
        ),
        dict(
            x=0.87, y=1.04, xref='paper', yref='paper', showarrow=False,
            text='<b>PRODUCTS &amp; RESIDUAL</b>', font=dict(size=12, color='#657789'), xanchor='left',
        ),
        dict(
            x=0.02, y=-0.08, xref='paper', yref='paper', showarrow=False,
            text='<b>MPSP</b>  $1.79/L&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; <b>CI</b>  0.1 g CO₂/MJ',
            font=dict(size=16, color='#17324d'), xanchor='left',
        ),
        dict(
            x=0.98, y=-0.08, xref='paper', yref='paper', showarrow=False,
            text=f'Weighted-average feed: {weighted_average_feed_rate:,.0f} kg/h',
            font=dict(size=11, color='#7a8997'), xanchor='right',
        ),
    ],
)

# Interactive HTML plus static image exports (static export requires Kaleido).
fig.write_html('agile_biorefinery_sankey.html', include_plotlyjs='cdn')
fig.write_image('agile_biorefinery_sankey.png', scale=2)
fig.write_image('agile_biorefinery_sankey.svg')
