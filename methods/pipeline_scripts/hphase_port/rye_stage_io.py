"""FASTA, PAF and BED access shared by the post-assembly stages."""
import csv
import re
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

CHROMS = tuple(f"chr{g}{s}" for g in range(1, 8) for s in ("A", "B"))
LINEAGES = ("primary", "hap1", "hap2")
DNA_COMPLEMENT = str.maketrans("ACGTRYMKBDHVNacgtrymkbdhvn", "TGCAYRKMVHDBNtgcayrkmvhdbn")


def reverse_complement(sequence):
    return sequence.translate(DNA_COMPLEMENT)[::-1]


class Fasta:
    """Read genomic intervals without creating a sidecar next to a protected reference."""

    def __init__(self, path):
        self.path = Path(path)
        self.records = {}
        fai = Path(f"{path}.fai")
        if fai.is_file():
            with fai.open() as handle:
                for line in handle:
                    name, size, offset, bases, width, *_ = line.split()
                    self.add(name, int(size), int(offset), int(bases), int(width))
        else:
            with self.path.open("rb") as handle:
                name = None
                while True:
                    line = handle.readline()
                    if not line or line.startswith(b">"):
                        if name is not None:
                            self.add(name, size, offset, bases, width)
                        if not line:
                            break
                        name = line[1:].split()[0].decode()
                        size, offset, bases, width = 0, handle.tell(), 0, 0
                        continue
                    if name is None or not (seq := line.rstrip(b"\r\n")):
                        raise ValueError(f"{path}: expected a nonblank FASTA sequence line")
                    if not bases:
                        bases, width = len(seq), len(line)
                    elif size % bases or len(seq) > bases:
                        raise ValueError(f"{path}: inconsistent FASTA wrapping for {name}")
                    size += len(seq)
        if not self.records:
            raise ValueError(f"{path}: no FASTA records")

    def add(self, name, size, offset, bases, width):
        if name in self.records or size <= 0 or not 0 < bases <= width:
            raise ValueError(f"{self.path}: duplicate or empty FASTA record {name}")
        self.records[name] = (size, offset, bases, width)

    def lengths(self):
        return {name: entry[0] for name, entry in self.records.items()}

    def fetch(self, name, start=0, end=None):
        size, offset, bases, width = self.records[name]
        end = size if end is None else end
        if not 0 <= start <= end <= size:
            raise ValueError(f"{name}:{start}-{end} outside length {size}")
        if start == end:
            return ""
        lo = offset + (start // bases) * width + start % bases
        hi = offset + ((end - 1) // bases) * width + (end - 1) % bases + 1
        with self.path.open("rb") as handle:
            handle.seek(lo)
            sequence = handle.read(hi - lo).replace(b"\n", b"").replace(b"\r", b"")
        if len(sequence) != end - start:
            raise ValueError(f"{self.path}: FASTA index disagrees for {name}:{start}-{end}")
        return sequence.decode("ascii").upper()

    def chunks(self, name, start=0, end=None, strand="+", chunk_size=1_000_000):
        end = self.records[name][0] if end is None else end
        if strand == "+":
            for i in range(start, end, chunk_size):
                yield self.fetch(name, i, min(i + chunk_size, end))
        elif strand == "-":
            for i in range(end, start, -chunk_size):
                yield reverse_complement(self.fetch(name, max(i - chunk_size, start), i))
        else:
            raise ValueError(f"{name}: invalid strand {strand}")


def write_fasta(handle, name, pieces):
    print(f">{name}", file=handle)
    tail = ""
    for piece in pieces:
        piece = tail + piece
        stop = len(piece) - len(piece) % 80
        if stop:
            handle.write("\n".join(piece[i:i+80] for i in range(0, stop, 80)) + "\n")
        tail = piece[stop:]
    if tail:
        print(tail, file=handle)


def write_table(path, header, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read_table(path):
    with open(path) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def merge_intervals(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1]:
            result[-1] = (result[-1][0], max(result[-1][1], end))
        else:
            result.append((start, end))
    return result


class Bed:
    def __init__(self, path):
        regions = defaultdict(list)
        with open(path) as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                name, start, end, *_ = line.rstrip().split("\t")
                start, end = int(start), int(end)
                if not 0 <= start < end:
                    raise ValueError(f"{path}: invalid interval {line.rstrip()}")
                regions[name].append((start, end))
        self.regions = {name: merge_intervals(items) for name, items in regions.items()}
        self.ends = {name: [end for _, end in items] for name, items in self.regions.items()}

    def overlap(self, name, start, end):
        if end <= start or name not in self.regions:
            return 0
        items = self.regions[name]
        i = bisect_right(self.ends[name], start)
        result = 0
        while i < len(items) and items[i][0] < end:
            left, right = items[i]
            result += min(right, end) - max(left, start)
            i += 1
        return result


@dataclass(frozen=True)
class Paf:
    query: str
    qlen: int
    qstart: int
    qend: int
    strand: str
    target: str
    tlen: int
    start: int
    end: int
    matches: int
    block: int
    mapq: int
    tags: dict

    @property
    def identity(self):
        return self.matches / self.block

    def oriented_query(self, strand):
        if strand != self.strand:
            return self.qlen - self.qend, self.qlen - self.qstart
        return self.qstart, self.qend


def read_paf(path):
    with open(path) as handle:
        for row in handle:
            if not row.strip():
                continue
            f = row.rstrip("\n").split("\t")
            yield Paf(f[0], *map(int, f[1:4]), f[4], f[5], *map(int, f[6:12]),
                      {tag[:2]: tag[5:] for tag in f[12:]})


def canonical_chrom(name):
    match = re.fullmatch(r"(?:chr)?([1-7][AB])(?:_hap[12])?", name, re.I)
    return f"chr{match[1].upper()}" if match else None


def assembly_chromosomes(fasta):
    result = {}
    for name in fasta.records:
        chromosome = canonical_chrom(name)
        if chromosome:
            if chromosome in result:
                raise ValueError(f"{fasta.path}: multiple sequences for {chromosome}")
            result[chromosome] = name
    return result
