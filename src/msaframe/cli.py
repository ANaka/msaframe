#!/usr/bin/env python3
"""Colorful CLI for exploring MSAs by residue position."""

from __future__ import annotations
import sys
import readline  # enables arrow keys, history in input()
from . import MSAFrame

# Clustal X color scheme - background colors with black text
# Uses 256-color ANSI codes: 48;5;X for background, 38;5;0 for black text
BLK = '38;5;232'  # Near-black text for readability
AA_COLORS = {
    # Orange: Glycine
    'G': f'\033[{BLK};48;5;208m',
    # Yellow: Proline
    'P': f'\033[{BLK};48;5;220m',
    # Blue: Hydrophobic (A, V, L, I, M, F, W)
    'A': f'\033[{BLK};48;5;33m', 'V': f'\033[{BLK};48;5;33m', 'L': f'\033[{BLK};48;5;33m',
    'I': f'\033[{BLK};48;5;33m', 'M': f'\033[{BLK};48;5;33m', 'F': f'\033[{BLK};48;5;33m',
    'W': f'\033[{BLK};48;5;33m',
    # Green: Hydroxyl + Amine (S, T, N, Q)
    'S': f'\033[{BLK};48;5;34m', 'T': f'\033[{BLK};48;5;34m', 'N': f'\033[{BLK};48;5;34m',
    'Q': f'\033[{BLK};48;5;34m',
    # Red: Positive charge (K, R)
    'K': f'\033[97;48;5;196m', 'R': f'\033[97;48;5;196m',  # White text on red
    # Magenta: Negative charge (D, E)
    'D': f'\033[{BLK};48;5;199m', 'E': f'\033[{BLK};48;5;199m',
    # Cyan: Aromatic/His (H, Y)
    'H': f'\033[{BLK};48;5;51m', 'Y': f'\033[{BLK};48;5;51m',
    # Pink: Cysteine
    'C': f'\033[{BLK};48;5;213m',
    # Gap: white background with black dash
    '-': f'\033[{BLK};48;5;255m', '.': f'\033[{BLK};48;5;255m',
}
RESET = '\033[0m'
BOLD = '\033[1m'
DIM = '\033[2m'
CYAN = '\033[96m'
YELLOW = '\033[93m'
GREEN = '\033[92m'
GRAY = '\033[90m'


def vertical_pos_labels(positions: list[int | None], pad: int = 0, breaks: set[int] | None = None, sparse: bool = False) -> list[str]:
    """Generate vertical position labels for alignment display.

    Args:
        positions: List of position numbers (None for gaps)
        pad: Left padding (for sequence ID column)
        breaks: Set of indices where a separator should be inserted before
        sparse: If True, only show every other position (for contiguous ranges)

    Returns:
        List of strings, one per row of digits (top to bottom)
    """
    if not positions:
        return []

    breaks = breaks or set()

    # Get max of non-None positions
    non_none = [p for p in positions if p is not None]
    if not non_none:
        return []

    max_pos = max(non_none)
    num_digits = len(str(max_pos))

    rows = []
    for digit_idx in range(num_digits):
        # digit_idx 0 = most significant digit
        divisor = 10 ** (num_digits - digit_idx - 1)
        row_chars = []
        for i, pos in enumerate(positions):
            if i in breaks:
                row_chars.append(' ')
            if pos is None:
                row_chars.append(' ')
            elif sparse and i % 2 == 1:
                # Skip odd indices in sparse mode
                row_chars.append(' ')
            elif pos >= divisor:
                digit = (pos // divisor) % 10
                row_chars.append(str(digit))
            else:
                row_chars.append(' ')
        rows.append(' ' * pad + ''.join(row_chars))

    return rows


def is_contiguous(positions: list[int | None]) -> bool:
    """Check if positions form a contiguous range with no gaps."""
    # Any None means there's a gap in the reference
    if None in positions:
        return False
    if len(positions) < 2:
        return True
    for i in range(1, len(positions)):
        if positions[i] != positions[i-1] + 1:
            return False
    return True


def colorize(residue: str) -> str:
    """Colorize a single residue."""
    color = AA_COLORS.get(residue.upper(), '')
    return f"{color}{residue}{RESET}"


def colorize_seq(seq: str) -> str:
    """Colorize a sequence string."""
    return ''.join(colorize(r) for r in seq)


def read_stockholm(path: str) -> dict[str, str]:
    """Parse Stockholm format MSA."""
    seqs = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#') or line == '//':
                continue
            parts = line.split()
            if len(parts) == 2:
                seq_id, seq = parts
                if seq_id not in seqs:
                    seqs[seq_id] = seq
    return seqs


def read_fasta(path: str) -> dict[str, str]:
    """Parse FASTA format MSA."""
    seqs = {}
    current_id = None
    current_seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_id:
                    seqs[current_id] = ''.join(current_seq)
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
        if current_id:
            seqs[current_id] = ''.join(current_seq)
    return seqs


def load_msa(path: str) -> MSAFrame:
    """Load MSA from file (auto-detect format)."""
    with open(path) as f:
        first_line = f.readline().strip()

    if first_line.startswith('# STOCKHOLM'):
        seqs = read_stockholm(path)
    elif first_line.startswith('>'):
        seqs = read_fasta(path)
    else:
        raise ValueError(f"Unknown format: {first_line[:50]}")

    return MSAFrame(seqs)


def print_legend():
    """Print color legend (Clustal X scheme)."""
    print(f"\n{DIM}Colors: "
          f"{AA_COLORS['A']}hydrophobic{RESET} "
          f"{AA_COLORS['G']}G{RESET} "
          f"{AA_COLORS['P']}P{RESET} "
          f"{AA_COLORS['S']}polar{RESET} "
          f"{AA_COLORS['H']}HY{RESET} "
          f"{AA_COLORS['C']}C{RESET} "
          f"{AA_COLORS['K']}+{RESET} "
          f"{AA_COLORS['D']}-{RESET} "
          f"{AA_COLORS['-']}gap{RESET}\n")


def fuzzy_match(query: str, ids: list[str]) -> list[str]:
    """Find sequence IDs containing query (case-insensitive)."""
    q = query.lower()
    return [sid for sid in ids if q in sid.lower()]


class MSAExplorer:
    def __init__(self, msa: MSAFrame):
        self.msa = msa
        self.ref: str | None = None

    def run(self):
        print(f"\n{BOLD}{CYAN}MSA Explorer{RESET}")
        print(f"{self.msa}")
        print_legend()
        self.cmd_help()

        while True:
            try:
                prompt = f"{CYAN}{self.ref or 'no ref'}{RESET}> "
                line = input(prompt).strip()
                if not line:
                    continue
                self.handle(line)
            except EOFError:
                print()
                break
            except KeyboardInterrupt:
                print()
                continue

    def handle(self, line: str):
        parts = line.split()
        cmd = parts[0].lower()
        args = parts[1:]

        if cmd in ('q', 'quit', 'exit'):
            sys.exit(0)
        elif cmd in ('h', 'help', '?'):
            self.cmd_help()
        elif cmd in ('l', 'ls', 'list'):
            self.cmd_list(args)
        elif cmd in ('r', 'ref'):
            self.cmd_ref(args)
        elif cmd in ('p', 'pos', 'at'):
            self.cmd_pos(args)
        elif cmd in ('s', 'slice'):
            self.cmd_slice(args)
        elif cmd in ('c', 'col', 'column'):
            self.cmd_column(args)
        elif cmd in ('seq',):
            self.cmd_seq(args)
        elif cmd in ('find', 'f'):
            self.cmd_find(args)
        else:
            # Try as position if ref is set
            if self.ref and cmd.isdigit():
                self.cmd_pos([cmd])
            elif self.ref and '-' in cmd and all(p.isdigit() for p in cmd.split('-')):
                # Range like 50-60
                start, end = cmd.split('-')
                self.cmd_slice([start, end])
            else:
                print(f"{DIM}Unknown command: {cmd}. Type 'help' for commands.{RESET}")

    def cmd_help(self):
        print(f"""
{BOLD}Commands:{RESET}
  {YELLOW}ref <name>{RESET}      Set reference sequence (fuzzy match)
  {YELLOW}<pos>{RESET}           Show residues at position (needs ref)
  {YELLOW}<start>-<end>{RESET}   Show slice (needs ref)
  {YELLOW}pos <n>{RESET}         Show residues at position n in ref
  {YELLOW}slice <s> <e>{RESET}   Show positions [s, e) in ref
  {YELLOW}col <n>{RESET}         Show alignment column n
  {YELLOW}seq <name>{RESET}      Show full sequence
  {YELLOW}find <query>{RESET}    Search sequence IDs
  {YELLOW}list [query]{RESET}    List sequences (optional filter)
  {YELLOW}help{RESET}            Show this help
  {YELLOW}quit{RESET}            Exit
""")

    def cmd_list(self, args: list[str]):
        query = args[0] if args else None
        ids = self.msa.ids
        if query:
            ids = fuzzy_match(query, ids)

        if not ids:
            print(f"{DIM}No matches{RESET}")
            return

        print(f"\n{BOLD}Sequences ({len(ids)}):{RESET}")
        for sid in ids[:30]:
            marker = f"{GREEN}*{RESET}" if sid == self.ref else " "
            print(f"  {marker} {sid} ({self.msa.length(sid)} aa)")
        if len(ids) > 30:
            print(f"  {DIM}... and {len(ids) - 30} more{RESET}")
        print()

    def cmd_ref(self, args: list[str]):
        if not args:
            if self.ref:
                print(f"Current ref: {CYAN}{self.ref}{RESET} ({self.msa.length(self.ref)} aa)")
            else:
                print(f"{DIM}No reference set. Use: ref <name>{RESET}")
            return

        query = ' '.join(args)
        matches = fuzzy_match(query, self.msa.ids)

        if not matches:
            print(f"{DIM}No match for '{query}'{RESET}")
        elif len(matches) == 1:
            self.ref = matches[0]
            print(f"Reference: {CYAN}{self.ref}{RESET} ({self.msa.length(self.ref)} aa)")
        else:
            print(f"Multiple matches for '{query}':")
            for m in matches[:10]:
                print(f"  {m}")
            if len(matches) > 10:
                print(f"  {DIM}... and {len(matches) - 10} more{RESET}")

    def cmd_pos(self, args: list[str]):
        if not self.ref:
            print(f"{DIM}Set a reference first: ref <name>{RESET}")
            return
        if not args:
            print(f"{DIM}Usage: pos <position>{RESET}")
            return

        try:
            pos = int(args[0])
        except ValueError:
            print(f"{DIM}Invalid position: {args[0]}{RESET}")
            return

        # Handle 1-based input (common in biology)
        if pos < 1:
            print(f"{DIM}Position must be >= 1{RESET}")
            return
        pos -= 1  # Convert to 0-based

        try:
            col = self.msa.col(self.ref, pos)
            residues = self.msa.at(self.ref, pos)
        except IndexError as e:
            print(f"{DIM}{e}{RESET}")
            return

        ref_res = residues[self.ref]
        print(f"\n{BOLD}{self.ref} position {pos + 1}{RESET} (column {col}):")
        print(f"  {CYAN}{self.ref}{RESET}: {colorize(ref_res)}")
        print()

        # Group by residue
        by_res: dict[str, list[str]] = {}
        for sid, res in residues.items():
            if sid == self.ref:
                continue
            by_res.setdefault(res, []).append(sid)

        for res in sorted(by_res.keys(), key=lambda r: (r == '-', -len(by_res[r]))):
            sids = by_res[res]
            print(f"  {colorize(res)} ({len(sids)}): {', '.join(sids[:5])}", end='')
            if len(sids) > 5:
                print(f" {DIM}+{len(sids) - 5} more{RESET}")
            else:
                print()
        print()

    def cmd_slice(self, args: list[str]):
        if not self.ref:
            print(f"{DIM}Set a reference first: ref <name>{RESET}")
            return
        if len(args) < 2:
            print(f"{DIM}Usage: slice <start> <end>{RESET}")
            return

        try:
            start, end = int(args[0]), int(args[1])
        except ValueError:
            print(f"{DIM}Invalid range{RESET}")
            return

        # Convert to 0-based, end-exclusive
        start -= 1

        try:
            region = self.msa.slice(self.ref, start, end)
        except IndexError as e:
            print(f"{DIM}{e}{RESET}")
            return

        print(f"\n{BOLD}{self.ref} positions {start + 1}-{end}:{RESET}\n")

        # Calculate alignment columns for vertical labels
        start_col = self.msa.col(self.ref, start)
        end_col = self.msa.col(self.ref, end - 1) + 1
        col_positions = list(range(start_col, end_col))

        # Print vertical position numbers (1-based for display)
        # Use reference ungapped positions for labeling (None for gaps)
        ref_positions = []
        for col in col_positions:
            pos = self.msa.pos(self.ref, col)
            ref_positions.append(pos + 1 if pos is not None else None)

        # Padding: "  " + 25-char name + " " = 28 chars
        pad = 28
        # Use sparse labels for contiguous ranges (every other position)
        sparse = is_contiguous(ref_positions)
        for row in vertical_pos_labels(ref_positions, pad, sparse=sparse):
            print(row)

        # Show reference at top
        print(f"  {CYAN}{self.ref[:25]:25s}{RESET} {colorize_seq(region[self.ref])}")

        # Show all sequences in original order (ref highlighted when encountered)
        for sid in self.msa.ids:
            if sid == self.ref:
                print(f"  {CYAN}{sid[:25]:25s}{RESET} {colorize_seq(region[sid])}")
            else:
                print(f"  {sid[:25]:25s} {colorize_seq(region[sid])}")
        print()

    def cmd_column(self, args: list[str]):
        if not args:
            print(f"{DIM}Usage: col <column>{RESET}")
            return

        try:
            col = int(args[0])
        except ValueError:
            print(f"{DIM}Invalid column: {args[0]}{RESET}")
            return

        try:
            residues = self.msa.column(col)
        except IndexError as e:
            print(f"{DIM}{e}{RESET}")
            return

        print(f"\n{BOLD}Column {col}:{RESET}")

        # Group by residue
        by_res: dict[str, list[str]] = {}
        for sid, res in residues.items():
            by_res.setdefault(res, []).append(sid)

        for res in sorted(by_res.keys(), key=lambda r: (r == '-', -len(by_res[r]))):
            sids = by_res[res]
            print(f"  {colorize(res)} ({len(sids)}): {', '.join(sids[:5])}", end='')
            if len(sids) > 5:
                print(f" {DIM}+{len(sids) - 5} more{RESET}")
            else:
                print()
        print()

    def cmd_positions(self, positions: list[int]):
        """Show multiple positions as columns."""
        if not self.ref:
            print(f"{DIM}Set a reference first: ref <name>{RESET}")
            return

        # Convert to 0-based
        positions_0 = [p - 1 for p in positions]

        # Get columns for each position
        try:
            cols = [self.msa.col(self.ref, p) for p in positions_0]
        except IndexError as e:
            print(f"{DIM}{e}{RESET}")
            return

        # Find discontinuities (where positions jump by more than 1)
        breaks = set()
        for i in range(1, len(positions)):
            if positions[i] - positions[i-1] > 1:
                breaks.add(i)

        # Build vertical position labels with breaks
        pad = 28  # "  " + 25-char name + " "
        for row in vertical_pos_labels(positions, pad, breaks):
            print(row)

        def format_residues(seq):
            parts = []
            for i, c in enumerate(cols):
                if i in breaks:
                    parts.append(f'{DIM}│{RESET}')
                parts.append(colorize(seq[c]))
            return ''.join(parts)

        # Show reference at top
        print(f"  {CYAN}{self.ref[:25]:25s}{RESET} {format_residues(self.msa._seqs[self.ref])}")

        # Show all sequences in original order (ref highlighted when encountered)
        for sid in self.msa.ids:
            if sid == self.ref:
                print(f"  {CYAN}{sid[:25]:25s}{RESET} {format_residues(self.msa._seqs[sid])}")
            else:
                print(f"  {sid[:25]:25s} {format_residues(self.msa._seqs[sid])}")

    def cmd_seq(self, args: list[str]):
        if not args:
            print(f"{DIM}Usage: seq <name>{RESET}")
            return

        query = ' '.join(args)
        matches = fuzzy_match(query, self.msa.ids)

        if not matches:
            print(f"{DIM}No match for '{query}'{RESET}")
            return

        sid = matches[0]
        seq = self.msa.seq(sid, ungapped=True)
        print(f"\n{BOLD}{sid}{RESET} ({len(seq)} aa):\n")

        # Print in blocks of 60
        for i in range(0, len(seq), 60):
            chunk = seq[i:i+60]
            print(f"  {i+1:4d} {colorize_seq(chunk)}")
        print()

    def cmd_find(self, args: list[str]):
        if not args:
            print(f"{DIM}Usage: find <query>{RESET}")
            return
        self.cmd_list(args)


def parse_position_part(part: str) -> list[int]:
    """Parse a single part which can be a position or range."""
    part = part.strip()
    if '-' in part:
        start, end = part.split('-', 1)
        return list(range(int(start), int(end) + 1))
    else:
        return [int(part)]


def parse_query(query: str) -> tuple[str, list[int] | None, bool]:
    """Parse query like 'wichr:129', 'wichr:129-135', or 'wichr:95,130-135,180-185'.

    Returns (ref, positions, is_contiguous_range) where:
        - positions is None if no positions specified
        - positions is list of ints
        - is_contiguous_range indicates if it was a single contiguous range
    """
    if ':' not in query:
        return query, None, False

    ref, pos_part = query.rsplit(':', 1)

    # Split by comma and parse each part (can be single pos or range)
    parts = pos_part.split(',')
    positions = []
    for part in parts:
        positions.extend(parse_position_part(part))

    # Check if it's a single contiguous range (for display mode selection)
    is_contiguous = (
        len(parts) == 1 and
        '-' in parts[0] and
        len(positions) > 1
    )

    return ref, positions, is_contiguous


def main():
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <msa_file> [query]")
        print("  Supported formats: Stockholm (.sto), FASTA (.fasta, .fa)")
        print()
        print("  Query syntax:")
        print("    ref:pos              Show position (e.g., gtacr1:150)")
        print("    ref:start-end        Show range (e.g., wichr:129-135)")
        print("    ref:p1,p2,r1-r2,...  Mix positions and ranges (e.g., wichr:95,130-135,180-185)")
        print()
        print("  Without query, starts interactive mode.")
        sys.exit(1)

    path = sys.argv[1]
    try:
        msa = load_msa(path)
    except Exception as e:
        print(f"Error loading {path}: {e}")
        sys.exit(1)

    explorer = MSAExplorer(msa)

    # If query provided, run non-interactively
    if len(sys.argv) >= 3:
        query = sys.argv[2]
        try:
            ref, positions, is_range = parse_query(query)
        except ValueError:
            print(f"Invalid query: {query}")
            print("  Use ref:pos, ref:start-end, or ref:pos1,pos2,pos3")
            sys.exit(1)

        # Set reference
        matches = fuzzy_match(ref, msa.ids)
        if not matches:
            print(f"No sequence matching '{ref}'")
            sys.exit(1)
        elif len(matches) > 1:
            # Check for exact match first
            exact = [m for m in matches if m.lower() == ref.lower()]
            if exact:
                explorer.ref = exact[0]
            else:
                explorer.ref = matches[0]
                if len(matches) > 1:
                    print(f"{DIM}Matched: {explorer.ref} (also: {', '.join(matches[1:3])}...){RESET}")
        else:
            explorer.ref = matches[0]

        # Execute query
        if positions is None:
            # Just set ref, show info
            print(f"{CYAN}{explorer.ref}{RESET} ({msa.length(explorer.ref)} aa)")
        elif is_range:
            # Range - use slice display
            explorer.cmd_slice([str(positions[0]), str(positions[-1])])
        elif len(positions) == 1:
            # Single position
            explorer.cmd_pos([str(positions[0])])
        else:
            # Multiple positions - columnar display
            explorer.cmd_positions(positions)
    else:
        explorer.run()


if __name__ == '__main__':
    main()
