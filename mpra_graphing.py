import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np


def create_custom_colormaps():
    """Create custom colormaps matching the R script"""
    # Control colormap (green scale)
    control_colors = ['#edf8e9', '#bae4b3', '#74c476', '#31a354', '#006d2c']
    control_cmap = LinearSegmentedColormap.from_list('control', control_colors)
    
    # Treatment colormap (blue-white-red)
    treatment_cmap = plt.cm.RdBu_r
    
    return control_cmap, treatment_cmap

def create_genome_track_plot(df, assignments_df): #data_long, genes_df, genome_length, title, gene_stages_df, gene_filter_regex=r'^[peli]', flank_bp=5000):
    """Create the main genome track visualization with legends"""
    log = ""

    # conditions are in the first column of assignments_df
    conditions = assignments_df['column'].tolist()
    
    # Create sense/antisense pairs for each condition
    bands = []
    for condition in conditions:
        if not condition.endswith('_sense') and not condition.endswith('_antisense'):
            bands.extend([f"{condition}_sense", f"{condition}_antisense"])
        else:
            bands.append(condition)

    # Sort bands. Controls first, then pairs of controls/treatments with sense first, antisense second
    bands = sorted(
        bands,
        key=lambda x: (
            0 if 'ctrl' in x or 'control' in x else 1,
            x.split('_')[2] if 'ctrl' in x or 'control' in x else x.split('_')[1],
            'antisense' in x,
        )
    )
    
    log += f"Creating tracks for: {bands}"

    # genome_length is max base pair position in the data
    genome_length = df['bp'].max() if 'bp' in df.columns else 0

    # Step 1: melt
    data_long = df.melt(id_vars=['bp'], var_name='condition', value_name='log2fc')
    # Convert log2fc to numeric, errors='coerce' will turn non-numeric values into NaN
    data_long['log2fc'] = pd.to_numeric(data_long['log2fc'], errors='coerce')

    # Step 2: drop NaN values if desired
    data_long = data_long.dropna(subset=['log2fc'])

    # Step 3: merge with assignments
    data_long = data_long.merge(assignments_df, left_on='condition', right_on='column')

    # Step 4: clean up
    data_long = data_long[['bp', 'log2fc', 'condition', 'assignment']]
    data_long = data_long.rename(columns={'assignment': 'type'})

    # Fill strand: + if finishes by _sense, - if finishes by _antisense
    data_long['strand'] = data_long['condition'].apply(
        lambda x: '+' if x.endswith('_sense') else '-' if x.endswith('_antisense') else '+'
    )

    # Separate data by actual strand instead of duplicating
    sense_data = data_long[data_long['strand'] == '+'].copy()
    antisense_data = data_long[data_long['strand'] == '-'].copy()
    
    # Append '_sense' or '_antisense' to condition names if not already present
    sense_data['condition'] = sense_data['condition'].apply(
        lambda x: f"{x}_sense" if not x.endswith('_sense') else x
    )
    antisense_data['condition'] = antisense_data['condition'].apply(
        lambda x: f"{x}_antisense" if not x.endswith('_antisense') else x
    )
    data_expanded = pd.concat([sense_data, antisense_data], ignore_index=True)
    
    # Create layout
    band_h = 1
    gap_in = 0.15
    gap_bt = 0.5
    posv = 0
    
    layout = []
    for j, band in enumerate(bands):
        ymid = posv
        posv -= band_h
        if j % 2 == 1:
            posv -= gap_in
        
        layout.append({
            'condition': band,
            'ymid': ymid,
            'ymin': ymid - band_h/2,
            'ymax': ymid + band_h/2
        })
    
    layout_df = pd.DataFrame(layout)
    
    # Create figure with extra space for legends
    fig, ax = plt.subplots(figsize=(24, 15))
    
    # Create custom colormaps
    control_cmap, treatment_cmap = create_custom_colormaps()
    
    # Plot background rectangles
    for _, row in layout_df.iterrows():
        rect = patches.Rectangle(
            (data_expanded['bp'].min() if len(data_expanded) > 0 else 0, row['ymin']),
            (data_expanded['bp'].max() - data_expanded['bp'].min()) if len(data_expanded) > 0 else genome_length,
            band_h,
            facecolor='#F7F7F7',
            edgecolor='none'
        )
        ax.add_patch(rect)
    
    # Plot control data
    control_data = data_expanded[data_expanded['type'] == 'control'].copy()
    if len(control_data) > 0:
        control_data = control_data.merge(layout_df, on='condition', how='left')
        
        for _, row in control_data.iterrows():
            if pd.notna(row['log2fc']):
                norm_val = np.clip((row['log2fc'] - 2) / (5 - 2), 0, 1)
                color = control_cmap(norm_val)
                
                ax.plot([row['bp'], row['bp']], [row['ymin'], row['ymax']], 
                        color=color, linewidth=2, solid_capstyle='butt')
    
    # Plot treatment data
    treatment_data = data_expanded[data_expanded['type'] == 'treatment'].copy()
    if len(treatment_data) > 0:
        treatment_data = treatment_data.merge(layout_df, on='condition', how='left')
        
        if treatment_data['log2fc'].notna().any():
            treat_min = treatment_data['log2fc'].min()
            treat_max = treatment_data['log2fc'].max()
            treat_range = max(abs(treat_min), abs(treat_max))
            
            for _, row in treatment_data.iterrows():
                if pd.notna(row['log2fc']):
                    norm_val = (row['log2fc'] + treat_range) / (2 * treat_range)
                    norm_val = np.clip(norm_val, 0, 1)
                    color = treatment_cmap(norm_val)
                    
                    ax.plot([row['bp'], row['bp']], [row['ymin'], row['ymax']], 
                            color=color, linewidth=2, solid_capstyle='butt')
    
    gene_y_start = 0
    # Plot genes if available
    # if len(genes_df) > 0:
    #     gene_y_start = layout_df['ymin'].min() - 2
        
    #     # Filter for relevant genes
    #     relevant_genes = genes_df[genes_df['name'].str.match(gene_filter_regex, case=False, na=False)]

    #     # Join with gene_stages_df
    #     relevant_genes = relevant_genes.merge(gene_stages_df, on='name', how='left')
    #     B_PD = relevant_genes.copy()

    #     # Sort genes by start position
    #     relevant_genes = relevant_genes.sort_values(by='start').reset_index(drop=True)
        
    #     # Define stage colors
    #     stage_colors = {
    #         'IE': '#E41A1C',
    #         'E': 'darkorange', 
    #         'E-L': '#4DAF4A',
    #         'L': '#984EA3',
    #         'Unknown': 'lightgray'
    #     }

    #     current_x_per_row = [0, 0, 0, 0]
    #     start_row = 0
        
    #     # Store gene positions and labels for later text positioning
    #     gene_positions = []
        
    #     for i, (_, gene) in enumerate(relevant_genes.iterrows()):
    #         # Find available row for the gene
    #         available_row = -1
    #         for j in range(len(current_x_per_row)):
    #             if gene["start"] > current_x_per_row[(start_row+j) % len(current_x_per_row)]:
    #                 available_row = (start_row + j) % len(current_x_per_row)
    #                 current_x_per_row[available_row] = gene["end"]
    #                 break
    #         if available_row == -1:
    #             current_x_per_row.append(gene["end"])
    #             available_row = len(current_x_per_row) - 1

    #         start_row = (start_row + 1) % len(current_x_per_row)

    #         y_pos = gene_y_start - available_row * 1.2
            
    #         # Simple stage assignment based on name
            
    #         gene_color = stage_colors.get(gene["stage"], 'lightgray')
            
    #         # Gene arrow
    #         if gene['strand'] == '+':
    #             arrow = patches.FancyArrowPatch(
    #                 (gene['start'], y_pos), (gene['end'], y_pos),
    #                 arrowstyle='->', mutation_scale=20, 
    #                 facecolor=gene_color, edgecolor='black', linewidth=0.5
    #             )
    #         else:
    #             arrow = patches.FancyArrowPatch(
    #                 (gene['end'], y_pos), (gene['start'], y_pos),
    #                 arrowstyle='->', mutation_scale=20,
    #                 facecolor=gene_color, edgecolor='black', linewidth=0.5
    #             )
    #         ax.add_patch(arrow)
            
    #         # Store gene info for text positioning
    #         mid_pos = (gene['start'] + gene['end']) / 2
    #         gene_positions.append({
    #             'name': gene['name'],
    #             'mid_pos': mid_pos,
    #             'y_pos': y_pos,
    #             'color': gene_color,
    #             'row': available_row,
    #             'start': gene['start'],
    #             'end': gene['end']
    #         })
        
    #     # Function to estimate text width in data coordinates
    #     def estimate_text_width(text, fontsize=8):
    #         # Rough estimate: each character is about 0.6 * fontsize in points
    #         # Convert to data coordinates (this is an approximation)
    #         xlim = ax.get_xlim()
    #         fig_width_inches = ax.figure.get_figwidth()
    #         data_per_inch = (xlim[1] - xlim[0]) / fig_width_inches
    #         points_per_inch = 72
    #         char_width_data = (0.6 * fontsize / points_per_inch) * data_per_inch
    #         return len(text) * char_width_data
        
    #     # Function to resolve overlapping text positions
    #     def resolve_text_positions_improved(gene_positions):
    #         # Group genes by row
    #         rows = {}
    #         for gene in gene_positions:
    #             row = gene['row']
    #             if row not in rows:
    #                 rows[row] = []
    #             rows[row].append(gene)
            
    #         # Process each row separately
    #         for row_idx, genes_in_row in rows.items():
    #             if len(genes_in_row) <= 1:
    #                 # Single gene, no overlap possible
    #                 for gene in genes_in_row:
    #                     gene['text_pos'] = gene['mid_pos']
    #                     gene['needs_line'] = False
    #                 continue
                    
    #             # Sort by position
    #             genes_in_row.sort(key=lambda x: x['mid_pos'])
                
    #             # Initialize positions
    #             for gene in genes_in_row:
    #                 gene['text_pos'] = gene['mid_pos']
    #                 gene['needs_line'] = False
                
    #             # Iteratively resolve overlaps
    #             max_iterations = 20
    #             for iteration in range(max_iterations):
    #                 overlaps_resolved = True
                    
    #                 for i in range(len(genes_in_row) - 1):
    #                     current_gene = genes_in_row[i]
    #                     next_gene = genes_in_row[i + 1]
                        
    #                     # Calculate text widths
    #                     current_width = estimate_text_width(current_gene['name'])
    #                     next_width = estimate_text_width(next_gene['name'])
                        
    #                     # Required spacing between text centers
    #                     required_spacing = (current_width + next_width) / 2 + 3000  # Add padding
                        
    #                     # Current spacing
    #                     current_spacing = next_gene['text_pos'] - current_gene['text_pos']
                        
    #                     if current_spacing < required_spacing:
    #                         # Overlap detected, move them apart
    #                         overlap = required_spacing - current_spacing
                            
    #                         # Move both genes away from each other
    #                         current_gene['text_pos'] -= overlap / 2
    #                         next_gene['text_pos'] += overlap / 2
                            
    #                         # Mark as needing lines if moved significantly
    #                         if abs(current_gene['text_pos'] - current_gene['mid_pos']) > 800:
    #                             current_gene['needs_line'] = True
    #                         if abs(next_gene['text_pos'] - next_gene['mid_pos']) > 800:
    #                             next_gene['needs_line'] = True
                            
    #                         overlaps_resolved = False
                    
    #                 if overlaps_resolved:
    #                     break
                
    #             # Keep text positions within reasonable bounds
    #             xlim = ax.get_xlim()
    #             for gene in genes_in_row:
    #                 text_width = estimate_text_width(gene['name'])
    #                 if gene['text_pos'] - text_width/2 < xlim[0]:
    #                     gene['text_pos'] = xlim[0] + text_width/2
    #                     gene['needs_line'] = True
    #                 elif gene['text_pos'] + text_width/2 > xlim[1]:
    #                     gene['text_pos'] = xlim[1] - text_width/2
    #                     gene['needs_line'] = True
        
    #     # Resolve text positions
    #     resolve_text_positions_improved(gene_positions)
        
    #     # Draw text labels and connecting lines
    #     for gene_info in gene_positions:
    #         text_y = gene_info['y_pos'] - 0.8  # Move text further down
            
    #         # Draw connecting line if needed
    #         if gene_info.get('needs_line', False):
    #             # Draw a subtle line from gene center to text
    #             ax.plot([gene_info['mid_pos'], gene_info['text_pos']], 
    #                 [gene_info['y_pos'] - 0.15, text_y + 0.15], 
    #                 color='gray', linewidth=0.8, alpha=0.6, linestyle='-')
            
    #         # Draw text
    #         ax.text(gene_info['text_pos'], text_y, gene_info['name'], 
    #             ha='center', va='top', fontsize=8, 
    #             color=gene_info['color'], fontweight='bold')

    # Formatting
    ax.set_xlim(0, genome_length)
    ax.set_ylim(gene_y_start - 4 * 1.2, layout_df['ymax'].max() + 1)

    # Y-axis labels
    ax.set_yticks(layout_df['ymid'])
    ax.set_yticklabels(layout_df['condition'], fontsize=8)

    # X-axis
    x_ticks = np.arange(0, genome_length, 5000)
    ax.set_xticks(x_ticks)
    ax.set_xticklabels([f"{x/1000:.0f}" for x in x_ticks])
    ax.set_xlabel(f"Genome Position (kb)", fontsize=12)

    ax.set_title("MPRA", fontsize=14, fontweight='bold')

    # Remove grid
    ax.grid(False)

    # Add separator line
    if len(layout_df) > 1:
        half = len(bands) // 2
        if half > 0 and half < len(layout_df):
            sep_y = (layout_df.iloc[half-1]['ymax'] + layout_df.iloc[half]['ymin']) / 2
            ax.axhline(y=sep_y, color='white', linewidth=0.5)

    # Add legends and colorbars
    # fig = self.add_colorbars_and_legends(fig, ax, control_data, treatment_data, genes_with_stages=gene_stages_df)

    plt.tight_layout()
    plt.subplots_adjust(right=0.8)

    return fig