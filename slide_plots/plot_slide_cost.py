"""
Slide panel 3: "The Value" — net annual savings from GUD POC test.

Single figure (3.83 × 3.83 in). Shows net annual savings ($) vs test cost ($)
for the GUD syndromic use case, at different treatment costs.

Economics:
  SOC:    each presentation → consultation ($C) + 80% get treatment ($T)
  New dx: each presentation → consultation ($C) + test ($x) + only positives treated ($T)
  Net savings = avoided_treatments × T - total_presentations × x
"""

import sciris as sc
import numpy as np
import matplotlib.pyplot as pl
import sys; sys.path.insert(0, '..')
from utils import set_font

RESULTS_DIR = '../results'
FIGURES_DIR = '.'

PERIOD = (2026, 2035)
CONSULTATION_COST = 2.0  # $ per visit (same under both scenarios, cancels out)


def load_scenario(scenario):
    df = sc.loadobj(f'{RESULTS_DIR}/treatment_outcomes_{scenario}.df').copy()
    sub = df[(df['year'] >= PERIOD[0]) & (df['year'] <= PERIOD[1])]
    return sub


def plot():
    set_font(size=12)
    fig, ax = pl.subplots(figsize=(3.83, 3.83), facecolor='white')
    fig.subplots_adjust(left=0.22, right=0.95, top=0.95, bottom=0.14)

    soc_sub  = load_scenario('soc')
    both_sub = load_scenario('both')

    # GUD volumes (annual averages 2026–2035)
    soc_treated  = soc_sub['gud_syndromic_treated'].mean()
    both_treated = both_sub['gud_syndromic_treated'].mean()
    total_presentations = soc_treated / 0.80  # 80% of presentations treated under SOC
    avoided_treatments = soc_treated - both_treated

    # Test cost range
    test_costs = np.linspace(0, 5, 200)

    # Treatment cost scenarios
    tx_scenarios = [
        (3,  '-',  2.0, '#1B9E77'),
        (5,  '--', 2.0, '#E8453C'),
        (10, ':',  2.0, '#3B82F6'),
    ]

    for tx_cost, ls, lw, color in tx_scenarios:
        # Net savings = avoided_treatments × tx_cost - presentations × test_cost
        net_savings = avoided_treatments * tx_cost - total_presentations * test_costs
        ax.plot(test_costs, net_savings / 1e3, color=color, linewidth=lw,
                linestyle=ls, label=f'Treatment = ${tx_cost}')

        # Break-even marker
        breakeven = avoided_treatments * tx_cost / total_presentations
        ax.plot(breakeven, 0, 'o', color=color, markersize=5, zorder=5)
        ax.annotate(f'${breakeven:.1f}',
                    xy=(breakeven, 0), xytext=(breakeven, -12),
                    fontsize=8, fontweight='bold', color=color,
                    ha='center', va='top')

    # Zero line and shading
    ax.axhline(0, color='#333333', linewidth=0.8, alpha=0.4)
    ax.fill_between(test_costs, ax.get_ylim()[0] if ax.get_ylim()[0] < 0 else -200,
                    0, color='#ffcccc', alpha=0.2, zorder=0)
    ylims = ax.get_ylim()
    ax.fill_between(test_costs, 0, ylims[1] if ylims[1] > 0 else 200,
                    color='#ccffcc', alpha=0.2, zorder=0)

    # Zone labels
    ax.text(0.3, 0.75, 'Cost-saving', fontsize=10, fontweight='bold',
            color='#2e7d32', alpha=0.6, transform=ax.transAxes)
    ax.text(0.55, 0.12, 'Net cost', fontsize=10, fontweight='bold',
            color='#c62828', alpha=0.6, transform=ax.transAxes)

    ax.set_xlabel('Test cost ($)', fontsize=11)
    ax.set_ylabel('Net savings per year ($K)\nGUD syndromic pathway', fontsize=10)
    ax.set_xlim(0, 5)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    ax.legend(fontsize=8.5, frameon=False, loc='upper right',
              handlelength=1.8, handletextpad=0.4)

    pl.savefig(f'{FIGURES_DIR}/slide_cost.png', dpi=300, facecolor='white', bbox_inches=None)
    print(f'Saved {FIGURES_DIR}/slide_cost.png')
    pl.close(fig)


if __name__ == '__main__':
    plot()
