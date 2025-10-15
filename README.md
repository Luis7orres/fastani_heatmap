# FastANI Interactive Heatmap Generator

Pairwise ANI analysis pipeline for bacterial genomes. Runs FastANI comparisons and generates clustered heatmaps.

## Requirements

- FastANI (v1.3+)
- Python 3.7+: `pandas`, `numpy`, `scipy`, `plotly`, `kaleido`

## Usage

### Run pairwise comparisons
```bash
./fastani_pairwise.sh <genomes_dir> <output_dir> [threads]
```
Genomes must be named `GENOME_*.fna`

### Generate heatmap

Put `clustered_heatmap.py` in the results folder and run:

```python
cd results
python3 clustered_heatmap.py
```

Outputs:
- `<pathogen>.html` - Interactive heatmap
- `<pathogen>.jpeg` - High-res image
- `log.txt` - Statistics

## Notes

- ANI ≥95% = same species
- Missing comparisons filled with 75% (different species)
- For N genomes: N×(N-1) comparisons
