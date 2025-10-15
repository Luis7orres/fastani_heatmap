#!/usr/bin/env python3
import sys
import os
import pandas as pd
import numpy as np
from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram
from scipy.spatial.distance import squareform
import plotly.graph_objects as go
import plotly.io as pio

script_dir = os.path.dirname(os.path.abspath(__file__))
log_path = os.path.join(script_dir, "log.txt")

sys.stdout = open(log_path, 'w') # Redirect standard output to log file
sys.stderr = sys.stdout # Redirect errors to same file

def extract_folder_name(file_path):
    # Get pathogen name from script folder
    pathogen_name = os.path.basename(os.path.dirname(script_dir))
    
    # Generate abbreviation automatically
    words = pathogen_name.replace('_', ' ').split()
    abbreviation = ''.join(word[0].upper() for word in words) + '_'
    
    parts = file_path.split('/')
    for i,p in enumerate(parts):
        if p.startswith('GENOME_') and i>0:
            return parts[i-1].replace(pathogen_name + '_', abbreviation)
    # fallback
    return os.path.basename(os.path.dirname(file_path)).replace(pathogen_name + '_', abbreviation)

def load_fastani(fp):
    return pd.read_csv(
        fp, sep='\t', header=None, comment='#',
        names=['query','reference','ani','bfrags','tfrags']
    )

def build_ani_matrix_raw(df):
    """
    Version WITHOUT coverage corrections - uses raw ANI values
    """
    print(f"Building ANI matrix:")
    print(f"  - Using direct fastANI values")
    print(f"  - Filling missing values with 75% (different species)")
    
    # Calculate coverage fraction only for statistics
    df['coverage_fraction'] = df['bfrags'] / df['tfrags']
    
    # Extract genome names
    df['q'] = df['query'].map(extract_folder_name)
    df['r'] = df['reference'].map(extract_folder_name)
    
    # Get all unique genomes
    all_genomes = sorted(set(df['q']).union(set(df['r'])))
    
    # Initialize matrix with default value 75% (key change)
    M = pd.DataFrame(75.0, index=all_genomes, columns=all_genomes, dtype=float)
    
    # Fill diagonal with 100%
    for genome in all_genomes:
        M.at[genome, genome] = 100.0
    
    # Comparison counter
    total_comparisons = 0
    
    # Fill matrix with raw ANI values (WITHOUT penalties)
    for _, row in df.iterrows():
        M.at[row['q'], row['r']] = row['ani']  # Raw ANI value
        M.at[row['r'], row['q']] = row['ani']  # Raw ANI value
        total_comparisons += 1
    
    return M, total_comparisons

def compute_stats_raw(mat, df, total_comparisons, threshold=95.0):
    """
    Compute statistics for ANI values without corrections
    """
    # Calculate coverage fraction for all comparisons
    df['coverage_fraction'] = df['bfrags'] / df['tfrags']
    
    print(f"=== ANI ANALYSIS ===")
    print(f"Analyzed genomes: {mat.shape[0]}")
    print(f"fastANI comparisons: {total_comparisons}")
    print(f"Complete matrix: {mat.shape[0]}x{mat.shape[1]} = {mat.size}")
    
    # Detailed coverage statistics
    coverage_stats = df['coverage_fraction'].describe()
    print(f"\n=== COVERAGE STATISTICS (informative) ===")
    print(f"Min coverage: {coverage_stats['min']:.3f} ({coverage_stats['min']*100:.1f}%)")
    print(f"Q1 coverage: {coverage_stats['25%']:.3f} ({coverage_stats['25%']*100:.1f}%)")
    print(f"Median coverage: {coverage_stats['50%']:.3f} ({coverage_stats['50%']*100:.1f}%)")
    print(f"Q3 coverage: {coverage_stats['75%']:.3f} ({coverage_stats['75%']*100:.1f}%)")
    print(f"Max coverage: {coverage_stats['max']:.3f} ({coverage_stats['max']*100:.1f}%)")
    print(f"Mean coverage: {coverage_stats['mean']:.3f} ({coverage_stats['mean']*100:.1f}%)")
    
    # ANI statistics from FastANI (original values)
    ani_values = df['ani'].values
    print(f"\n=== FASTANI STATS ===")
    print(f"FastANI comparisons: {len(ani_values)}")
    print(f"ANI - Min: {ani_values.min():.2f}%, Q1: {np.percentile(ani_values,25):.2f}%, "
          f"Med: {np.median(ani_values):.2f}%, Mean: {ani_values.mean():.2f}%, "
          f"Q3: {np.percentile(ani_values,75):.2f}%, Max: {ani_values.max():.2f}%")
    
    pct_same_species_fastani = (ani_values >= threshold).sum() / len(ani_values) * 100
    print(f"% ≥ {threshold}% (same species) fastANI: {pct_same_species_fastani:.2f}%")
    
    # Final matrix statistics (includes default values)
    m = mat.values
    iu = np.triu_indices_from(m, 1)
    vals = m[iu]
    
    print(f"\n=== FINAL MATRIX STATISTICS ===")
    print(f"Upper triangular matrix comparisons: {len(vals)}")
    print(f"ANI final - Min: {vals.min():.2f}%, Q1: {np.percentile(vals,25):.2f}%, "
          f"Med: {np.median(vals):.2f}%, Mean: {vals.mean():.2f}%, "
          f"Q3: {np.percentile(vals,75):.2f}%, Max: {vals.max():.2f}%")
    
    pct_same_species_final = (vals >= threshold).sum() / len(vals) * 100
    print(f"% ≥ {threshold}% (same species) in final matrix: {pct_same_species_final:.2f}%")
    
    print()

def create_integrated_clustered_heatmap_raw(mat, threshold=95.0, output_html="clustered_heatmap.html"):
    if mat is None or mat.empty:
        print("ERROR: Unable to create heatmap: matrix is empty or None.")
        return None
        
    # Get pathogen name from script folder
    script_dir = os.path.dirname(os.path.abspath(__file__))
    pathogen_name = os.path.basename(os.path.dirname(script_dir))
    
    # Format pathogen name: first word capitalized, rest normal, no underscores
    words = pathogen_name.replace('_', ' ').split()
    formatted_pathogen = words[0].capitalize() + ' ' + ' '.join(words[1:]) if len(words) > 1 else words[0].capitalize()
    
    # Number of genomes
    num_genomes = mat.shape[0]
    
    print(f"Integrated heatmap for Escherichia coli genomes...")
    
    # Verify matrix integrity
    m = mat.values
    nan_count = np.isnan(m).sum()
    total_elements = m.size
    
    print(f"Matrix: {mat.shape[0]}x{mat.shape[1]} = {total_elements} elements")
    print(f"NaN values: {nan_count} ({nan_count/total_elements*100:.2f}%)")
    print(f"Correct values: {total_elements - nan_count} ({(total_elements - nan_count)/total_elements*100:.2f}%)")
    
    # Matrix should already be complete
    n = len(mat.index)
    
    if n < 2:
        print("ERROR: Not enough genomes for clustering.")
        return None
    
    print(f"Initializing clustering...")
    
    # --- 1) Clustering + reorder matrix ---
    dist = 100 - mat.values
    link = linkage(squareform(dist, checks=False), method='average')
    order = leaves_list(link)
    labels = mat.index.tolist()
    ordered = [labels[i] for i in order]
    mat_ord = mat.loc[ordered, ordered]
    
    print(f"Clustering complete.")

    # --- 2) Prepare SciPy dendrograms (no_plot=True) ---
    print("Generating dendrograms...")
    
    # Top
    dtop = dendrogram(link, labels=ordered, orientation='top', no_plot=True)
    # Right
    dright = dendrogram(link, labels=ordered, orientation='right', no_plot=True)

    # SciPy leaf position scales: leaves are at x,y = 5,15,25,...,10*(n-1)+5
    # To convert to 0..n-1:  pos_scaled = (pos_leaf - 5) / 10
    # ----- top dendro -----
    icoord_top = dtop['icoord']
    dcoord_top = dtop['dcoord']
    max_d = max(max(dc) for dc in dcoord_top) if dcoord_top else 1  # to fix height range

    top_traces = []
    for icoord, dcoord in zip(icoord_top, dcoord_top):
        xs = [(x - 5)/10 for x in icoord]      # scale 0..n-1
        ys = dcoord                            # cluster height
        top_traces.append(go.Scatter(
            x=xs, y=ys,
            mode='lines',
            line=dict(color='black', width=1.2),
            hoverinfo='none',
            showlegend=False
        ))

    # ----- right dendro -----
    icoord_r = dright['icoord']
    dcoord_r = dright['dcoord']
    right_traces = []
    for icoord, dcoord in zip(icoord_r, dcoord_r):
        ys = [( (n-1) - (y - 5)/10 ) for y in icoord]   # inverted rows
        xs = dcoord                                     # distance
        right_traces.append(go.Scatter(
            x=xs, y=ys,
            mode='lines',
            line=dict(color='black', width=1.2),
            hoverinfo='none',
            showlegend=False
        ))

    print("Dendrograms generated.")

    # --- 3) Heatmap with standard color scale ---
    print("Configuring heatmap...")
    
    # Standard color scale for raw ANI
    cs = [
        [0.00, '#8b0000'],   # 80%: Dark red (low confidence)
        [0.25, '#d73027'],   # 85%: Red  
        [0.50, '#fc8d59'],   # 90%: Orange
        [0.70, '#fee08b'],   # 94%: Yellow (just before threshold)
        [0.75, '#87ceeb'],   # 95%: LIGHT BLUE (species threshold)
        [0.85, '#74add1'],   # 97%: Medium blue
        [0.95, '#4575b4'],   # 99%: Intense blue
        [1.00, '#313695']    # 100%: Very dark blue
    ]
    
    heat = go.Heatmap(
        z=mat_ord.values,
        x=ordered, y=ordered,
        colorscale=cs, zmin=80, zmax=100,
        xaxis='x', yaxis='y',
        connectgaps=True,   # Connect values 
        colorbar=dict(
            title=dict(
                text="<b>ANI (%)</b>",
                font=dict(size=17)
            ),
            tickvals=[80,85,90,95,97,99,100],
            ticktext=['80%', '85%', '90%', '95%*', '97%', '99%', '100%'],
            tickfont=dict(size=16),
            x=0.92, len=0.84,
            thickness=14
        ),
        hovertemplate='<b>Query:</b> %{y}<br><b>Reference:</b> %{x}<br><b>ANI:</b> %{z:.2f}%<extra></extra>'
    )

    # --- 4) Assemble figure ---
    print("Generating integrated figure...")
    
    fig = go.Figure()

    # top dendrogram
    for tr in top_traces:
        fig.add_trace(tr.update(xaxis='x2', yaxis='y2'))
    # right dendrogram
    for tr in right_traces:
        fig.add_trace(tr.update(xaxis='x3', yaxis='y3'))
    # heatmap
    fig.add_trace(heat)

    # --- 5) Layout with fixed axes ---
    fig.update_layout(
        width=1400, height=1200, showlegend=False,
        title=dict(
            text=f"<b>FastANI Clustered Heatmap for <i>Escherichia coli</i></b>",
            x=0.5, font=dict(size=18), y=0.99
        ),
        # heatmap
        xaxis = dict(
            domain=[0.08,0.82], zeroline=False, showgrid=False,
            showticklabels=False,
            range=[-0.5, n-0.5]
        ),
        yaxis = dict(
            domain=[0.08,0.92], zeroline=False, showgrid=False,
            autorange='reversed', 
            showticklabels=False,
            range=[-0.5, n-0.5]
        ),
        # top dendro
        xaxis2 = dict(
            domain=[0.08,0.82], anchor='y2',
            zeroline=False, showticklabels=False, showgrid=False,
            range=[-0.5, n-0.5]
        ),
        yaxis2 = dict(
            domain=[0.92,0.99], anchor='x2',
            zeroline=False, showticklabels=False, showgrid=False,
            range=[0, max_d]
        ),
        # right dendro
        xaxis3 = dict(
            domain=[0.82,0.90], anchor='y3',
            zeroline=False, showticklabels=False, showgrid=False,
            range=[0, max_d]
        ),
        yaxis3 = dict(
            domain=[0.08,0.92], anchor='x3',
            zeroline=False, showticklabels=False, showgrid=False,
            range=[-0.5, n-0.5]
        ),
        margin=dict(l=30, r=120, t=20, b=40),
        paper_bgcolor='white', plot_bgcolor='white'
    )

    # Count statistics for annotation
    iu = np.triu_indices_from(mat.values, 1)
    vals = mat.values[iu]
    total_comparisons_displayed = len(vals)
    
    # Annotation with detailed information
    fig.add_annotation(
        text=f"<b>GENOMES: {num_genomes}</b>     |     <b>COMPARISONS: {total_comparisons_displayed}</b>     |     ANI ≥ {threshold}% = Same species     |     Raw FastANI values",
        xref="paper", yref="paper", x=0.5, y=0.02,
        showarrow=False, font=dict(size=14, color="black"),
        bgcolor="rgba(255,255,255,0.9)", bordercolor="black",
        borderwidth=1, borderpad=8
    )

    # Generate output filenames
    base_name = output_html.replace('.html', '')
    html_file = output_html
    jpeg_file = f"{base_name}.jpeg"

    print("Saving...")
    
    # Save files
    fig.write_html(html_file)
    print(f"HTML heatmap saved to '{html_file}'")
    
    # Save images with high resolution
    try:
        fig.write_image(jpeg_file, format="jpeg", width=1400, height=1200, scale=6)
        print(f"JPEG heatmap saved to '{jpeg_file}'")
    except Exception as e:
        print(f"Unable to save JPEG: {e}")

    print("Showing heatmap...")
    fig.show()
    return fig

def main():
    # Get folder where script is located
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Fixed input file
    infile = os.path.join(script_dir, "fastani_output.tsv")
    
    # Get pathogen name (folder before current one)
    pathogen_name = os.path.basename(os.path.dirname(script_dir))

    # Format pathogen name: first word capitalized, rest normal, no underscores
    words = pathogen_name.replace('_', ' ').split()
    formatted_pathogen = words[0].capitalize() + ' ' + ' '.join(words[1:]) if len(words) > 1 else words[0].capitalize()
    
    # Output file with pathogen name
    outfile = os.path.join(script_dir, f"{formatted_pathogen}.html")
    
    print("="*60)
    print("FASTANI HEATMAP GENERATOR - RAW VALUES (NO COVERAGE CORRECTIONS)")
    print("="*60)
    
    if not os.path.exists(infile):
        print(f"ERROR: File not found: {infile}")
        sys.exit(1)

    print(f"Loading FastANI results from '{infile}'...")
    df = load_fastani(infile)
    print(f"Loaded {len(df)} pairwise comparisons")
    
    print("\nBuilding ANI matrix without coverage corrections...")
    print("Strategy:")
    print("  - Using raw FastANI values directly")
    print("  - Filling missing comparisons with 85% (different species)")
    print("  - No penalties applied based on coverage")
    
    mat, total_comparisons = build_ani_matrix_raw(df)
    
    if mat is None or mat.empty:
        print("ERROR: Not enough data to continue.")
        sys.exit(1)
    
    print("\nComputing detailed statistics...")
    compute_stats_raw(mat, df, total_comparisons)
    
    print("Creating integrated clustered heatmap...")
    create_integrated_clustered_heatmap_raw(mat, threshold=95.0, output_html=outfile)
    
    print("\n" + "="*60)
    print("ANALYSIS COMPLETED SUCCESSFULLY")
    print("="*60)
    print(f"Output files generated:")
    print(f"  - HTML: {outfile}")
    print(f"  - JPEG: {outfile.replace('.html', '.jpeg')}")
    print("Done.")

if __name__=="__main__":
    main()

