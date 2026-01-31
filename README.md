# MSAFrame

Lightweight MSA wrapper with position-aware slicing. BYOMSA. Zero required deps.

## Installation

```bash
pip install msaframe
```

## Usage

```python
from msaframe import MSAFrame, read_fasta

# Create from dict
msa = MSAFrame({
    "human":  "MALW--KTGV",
    "mouse":  "MSLWGAKTGV",
    "fish":   "M-LWGA-TGV",
})

# Or load from FASTA
msa = MSAFrame(read_fasta("alignment.fasta"))
```

### Position-aware slicing

Query by ungapped positions in a reference sequence:

```python
# Get residues at position 3 (0-indexed) in human sequence
msa.at("human", 3)
# {'human': 'W', 'mouse': 'W', 'fish': 'W'}

# Slice positions [2, 6) in human coordinates
msa.slice("human", 2, 6)
# {'human': 'LW--K', 'mouse': 'LWGAK', 'fish': 'LWGA-'}
```

### Column access

Work directly with alignment columns:

```python
msa.column(0)           # Get first column as dict
msa.col("human", 3)     # Alignment column for human position 3
msa.pos("human", 5)     # Ungapped position at column 5 (None if gap)
```

### Sequence access

```python
msa["human"]                    # Gapped sequence
msa.seq("human", ungapped=True) # Without gaps
msa.length("human")             # Ungapped length
msa.ids                         # List of sequence IDs
msa.width                       # Alignment width (columns)
len(msa)                        # Number of sequences
```

### DataFrame export

Optional conversion to pandas or polars (install separately):

```python
df = msa.to_pandas()   # rows=sequences, columns=positions
df = msa.to_polars()
```

## API

| Method | Description |
|--------|-------------|
| `at(ref, pos)` | Residues at ungapped position in ref |
| `slice(ref, start, end)` | Slice by ungapped range [start, end) in ref |
| `column(col)` | Single alignment column by index |
| `col(ref, pos)` | Alignment column for ungapped position |
| `pos(ref, col)` | Ungapped position for column (None if gap) |
| `seq(id, ungapped=False)` | Get sequence, optionally without gaps |
| `length(id)` | Ungapped sequence length |
| `to_pandas()` | Export as pandas DataFrame |
| `to_polars()` | Export as polars DataFrame |

## License

MIT
