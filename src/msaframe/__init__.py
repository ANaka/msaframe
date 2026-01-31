"""Lightweight MSA wrapper with position-aware slicing. BYOMSA. Zero required deps."""

from __future__ import annotations


class MSAFrame:
    """DataFrame-like MSA with ungapped position indexing.

    Example:
        msa = MSAFrame({
            "human":  "MALW--KTGV",
            "mouse":  "MSLWGAKTGV",
            "fish":   "M-LWGA-TGV",
        })

        msa.at("human", 3)        # {"human": "W", "mouse": "W", "fish": "W"}
        msa.slice("human", 2, 6)  # {"human": "W--K", "mouse": "WGAK", ...}

        msa.to_pandas()           # Full alignment as pandas DataFrame
        msa.to_polars()           # Full alignment as polars DataFrame
    """

    def __init__(self, seqs: dict[str, str], gap_char: str = "-"):
        self._seqs = seqs
        self._gap = gap_char
        self._ids = list(seqs.keys())

        if not seqs:
            raise ValueError("Empty MSA")

        self._width = len(next(iter(seqs.values())))
        if not all(len(s) == self._width for s in seqs.values()):
            raise ValueError("All sequences must be the same length")

        # ungapped position -> alignment column for each sequence
        self._u2c: dict[str, list[int]] = {}
        # alignment column -> ungapped position (None if gap)
        self._c2u: dict[str, list[int | None]] = {}

        for sid, seq in seqs.items():
            u2c = []
            c2u = []
            for col, char in enumerate(seq):
                if char == gap_char:
                    c2u.append(None)
                else:
                    u2c.append(col)
                    c2u.append(len(u2c) - 1)
            self._u2c[sid] = u2c
            self._c2u[sid] = c2u

    @property
    def ids(self) -> list[str]:
        """Sequence identifiers."""
        return self._ids

    @property
    def width(self) -> int:
        """Alignment width (number of columns)."""
        return self._width

    def length(self, seq_id: str) -> int:
        """Ungapped length of a sequence."""
        return len(self._u2c[seq_id])

    def col(self, ref: str, pos: int) -> int:
        """Alignment column for ungapped position in reference sequence."""
        if pos < 0 or pos >= len(self._u2c[ref]):
            raise IndexError(f"Position {pos} out of range for {ref} (length {len(self._u2c[ref])})")
        return self._u2c[ref][pos]

    def pos(self, ref: str, col: int) -> int | None:
        """Ungapped position for alignment column in ref (None if gap)."""
        if col < 0 or col >= self._width:
            raise IndexError(f"Column {col} out of range (width {self._width})")
        return self._c2u[ref][col]

    def at(self, ref: str, pos: int) -> dict[str, str]:
        """Get residues at ungapped position `pos` in `ref` for all sequences."""
        c = self.col(ref, pos)
        return {sid: self._seqs[sid][c] for sid in self._ids}

    def slice(self, ref: str, start: int, end: int) -> dict[str, str]:
        """Slice by ungapped positions [start, end) in reference sequence.

        Returns dict mapping seq_id -> substring of aligned sequence.
        """
        if start < 0 or end > len(self._u2c[ref]) or start >= end:
            raise IndexError(f"Invalid range [{start}, {end}) for {ref}")

        start_col = self.col(ref, start)
        end_col = self.col(ref, end - 1) + 1
        return {sid: self._seqs[sid][start_col:end_col] for sid in self._ids}

    def column(self, col: int) -> dict[str, str]:
        """Get a single alignment column by index."""
        if col < 0 or col >= self._width:
            raise IndexError(f"Column {col} out of range (width {self._width})")
        return {sid: self._seqs[sid][col] for sid in self._ids}

    def seq(self, seq_id: str, ungapped: bool = False) -> str:
        """Get sequence by ID, optionally without gaps."""
        s = self._seqs[seq_id]
        return s.replace(self._gap, "") if ungapped else s

    def __getitem__(self, seq_id: str) -> str:
        """Get gapped sequence by ID."""
        return self._seqs[seq_id]

    def __len__(self) -> int:
        """Number of sequences."""
        return len(self._ids)

    def __repr__(self) -> str:
        return f"MSAFrame({len(self)} seqs × {self.width} cols)"

    # --- Optional DataFrame conversions ---

    def to_pandas(self):
        """Full alignment as pandas DataFrame (rows=seqs, cols=positions).

        Raises ImportError if pandas not installed.
        """
        import pandas as pd

        data = {"seq_id": self._ids}
        for c in range(self._width):
            data[c] = [self._seqs[sid][c] for sid in self._ids]
        return pd.DataFrame(data)

    def to_polars(self):
        """Full alignment as polars DataFrame (rows=seqs, cols=positions).

        Raises ImportError if polars not installed.
        """
        import polars as pl

        data = {"seq_id": self._ids}
        for c in range(self._width):
            data[c] = [self._seqs[sid][c] for sid in self._ids]
        return pl.DataFrame(data)


# --- Optional: simple FASTA parser, no deps ---

def read_fasta(path: str) -> dict[str, str]:
    """Minimal FASTA parser. No dependencies."""
    seqs = {}
    current_id = None
    current_seq: list[str] = []

    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_id:
                    seqs[current_id] = "".join(current_seq)
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
        if current_id:
            seqs[current_id] = "".join(current_seq)

    return seqs
