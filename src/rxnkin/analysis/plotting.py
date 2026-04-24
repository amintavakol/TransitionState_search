import matplotlib.pyplot as plt
import numpy as np
import os

def plot_reaction_profile(energies: dict, title: str, save_path: str):
    """
    Plots a staircase reaction energy profile with robust label placement.
    """
    labels = list(energies.keys())
    vals = list(energies.values())
    
    # Normalize to Reactant = 0
    base_e = vals[0]
    vals = [v - base_e for v in vals]
    
    fig, ax = plt.subplots(figsize=(10, 6))
    
    bar_width = 1.0
    x_pos = np.arange(len(labels)) * 3.0
    
    color_main = "#4A90E2"
    color_dash = "#A0C4FF"
    
    # Calculate a sensible offset for labels based on the Y-range
    # Use a minimum of 10 kcal/mol for the visual scale
    v_max = max(vals)
    v_min = min(vals)
    y_range = max(v_max - v_min, 10.0)
    offset = y_range * 0.08 
    
    for i in range(len(vals)):
        # Plot horizontal line
        ax.hlines(vals[i], x_pos[i] - bar_width/2, x_pos[i] + bar_width/2, 
                  color=color_main, linewidth=6, zorder=3)
        
        # Label with name and value
        label_text = f"{labels[i]}\n{vals[i]:.2f} kcal/mol"
        
        # Smart placement: TS above, others below, unless they overlap
        va = 'bottom' if i == 1 else 'top'
        y_label = vals[i] + offset if va == 'bottom' else vals[i] - offset
        
        ax.text(x_pos[i], y_label, label_text, 
                ha='center', va=va, fontsize=10, fontweight='bold',
                bbox=dict(facecolor='white', alpha=0.8, edgecolor=color_dash, boxstyle='round,pad=0.3'),
                zorder=4)

        # Connections
        if i < len(vals) - 1:
            ax.plot([x_pos[i] + bar_width/2, x_pos[i+1] - bar_width/2], 
                    [vals[i], vals[i+1]], 
                    color=color_dash, linestyle='--', linewidth=2, zorder=1)

    # Styling
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='y', linestyle=':', alpha=0.4)
    
    ax.set_ylabel("Relative Energy (kcal/mol)", fontsize=12, fontweight='bold')
    ax.set_title(title, fontsize=14, pad=25, fontweight='bold')
    
    # Set limits with padding
    ax.set_ylim(v_min - offset*3, v_max + offset*3)
    ax.set_xticks([])
    
    plt.tight_layout()
    plt.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close()
