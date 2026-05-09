"""GRCh37 <-> GRCh38 liftover for sumstats.

Uses pyliftover with UCSC chain files (auto-downloaded on first use).
"""
from __future__ import annotations

from pathlib import Path
from typing import Iterable

import pandas as pd
from pyliftover import LiftOver


_CACHED: dict[str, LiftOver] = {}


def _lo(direction: str) -> LiftOver:
    if direction not in _CACHED:
        if direction == "hg38_to_hg19":
            _CACHED[direction] = LiftOver("hg38", "hg19")
        elif direction == "hg19_to_hg38":
            _CACHED[direction] = LiftOver("hg19", "hg38")
        else:
            raise ValueError(direction)
    return _CACHED[direction]


def lift_position(chrom: str, pos: int, direction: str = "hg38_to_hg19") -> tuple[str, int] | None:
    lo = _lo(direction)
    res = lo.convert_coordinate(f"chr{chrom}" if not str(chrom).startswith("chr") else str(chrom), int(pos) - 1)
    if not res:
        return None
    new_chrom, new_pos, _strand, _conf = res[0]
    return new_chrom.replace("chr", ""), int(new_pos) + 1


def lift_dataframe(
    df: pd.DataFrame,
    chrom_col: str = "chromosome",
    pos_col: str = "position",
    direction: str = "hg38_to_hg19",
) -> pd.DataFrame:
    lo = _lo(direction)
    new_chrom = []
    new_pos = []
    for c, p in zip(df[chrom_col].astype(str), df[pos_col].astype(int)):
        res = lo.convert_coordinate(f"chr{c}" if not c.startswith("chr") else c, p - 1)
        if res:
            nc, np_, _s, _conf = res[0]
            new_chrom.append(nc.replace("chr", ""))
            new_pos.append(int(np_) + 1)
        else:
            new_chrom.append(None)
            new_pos.append(None)
    df = df.copy()
    df[chrom_col] = new_chrom
    df[pos_col] = new_pos
    return df.dropna(subset=[chrom_col, pos_col])
