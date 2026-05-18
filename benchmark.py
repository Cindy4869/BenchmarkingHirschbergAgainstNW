from __future__ import annotations
import json
import sys
import time
import tracemalloc
import warnings
from pathlib import Path
from statistics import mean
from typing import Dict, List, Optional
import random

from alignment import needleman_wunsch, hirschberg, is_valid_alignment

DNA = 'ACGT'
DEFAULT_REAL_EXAMPLES_PATH = Path(__file__).resolve().parent / 'data' / 'real_examples_insulin.json'


def random_dna(length: int, seed: Optional[int] = None) -> str:
    rng = random.Random(seed)
    return ''.join(rng.choice(DNA) for _ in range(length))


def peak_memory_kib(func, *args, **kwargs):
    tracemalloc.start()
    result = func(*args, **kwargs)
    current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return result, peak / 1024.0


def time_seconds(func, *args, **kwargs):
    start = time.perf_counter()
    result = func(*args, **kwargs)
    elapsed = time.perf_counter() - start
    return result, elapsed


def validation_examples() -> List[Dict]:
    return [
        {'name': 'toy1', 'x': 'ACGTT', 'y': 'ACTT'},
        {'name': 'toy2', 'x': 'GATTACA', 'y': 'GCATGCU'.replace('U', 'T')},
        {'name': 'toy3', 'x': 'AGTACGCA', 'y': 'TATGC'},
        {'name': 'real_like1', 'x': 'ATGCTAGCTA', 'y': 'ATGCGAGCTA'},
        {'name': 'real_like2', 'x': 'CGTACCTGA', 'y': 'CGTTCCTGA'},
    ]


def run_validation(match: int = 1, mismatch: int = -1, gap: int = -1) -> List[Dict]:
    rows = []
    for ex in validation_examples():
        nw = needleman_wunsch(ex['x'], ex['y'], match, mismatch, gap)
        hz = hirschberg(ex['x'], ex['y'], match, mismatch, gap)
        rows.append({
            'name': ex['name'],
            'len_x': len(ex['x']),
            'len_y': len(ex['y']),
            'nw_score': nw.score,
            'hz_score': hz.score,
            'same_score': nw.score == hz.score,
            'nw_valid': is_valid_alignment(nw.aligned_x, nw.aligned_y, ex['x'], ex['y']),
            'hz_valid': is_valid_alignment(hz.aligned_x, hz.aligned_y, ex['x'], ex['y']),
        })
    return rows


def _resolve_path(path) -> Path:
    p = Path(path)
    if p.exists():
        return p
    module_relative = Path(__file__).resolve().parent / p
    if module_relative.exists():
        return module_relative
    return p


def _sequence_key(example: Dict) -> str:
    for key in ('accession', 'id', 'name', 'entry_name'):
        value = example.get(key)
        if value:
            return str(value)
    raise ValueError('Each real sequence example needs an accession, id, name, or entry_name field.')


def load_real_example_pairs(data_path=DEFAULT_REAL_EXAMPLES_PATH) -> List[Dict]:
    path = _resolve_path(data_path)
    with path.open('r', encoding='utf-8') as f:
        data = json.load(f)

    examples = data.get('examples')
    if not isinstance(examples, list):
        raise ValueError(f'{path} must contain an "examples" list.')

    direct_pairs = [ex for ex in examples if 'x' in ex and 'y' in ex]
    if direct_pairs:
        return [
            {
                'name': ex.get('name', f'real_example_{idx}'),
                'x': ex['x'],
                'y': ex['y'],
                'seq1_id': ex.get('seq1_id', 'x'),
                'seq2_id': ex.get('seq2_id', 'y'),
                'seq1_label': ex.get('seq1_label', ex.get('seq1_id', 'x')),
                'seq2_label': ex.get('seq2_label', ex.get('seq2_id', 'y')),
            }
            for idx, ex in enumerate(direct_pairs, start=1)
        ]

    by_id = {}
    for ex in examples:
        key = _sequence_key(ex)
        by_id[key] = ex

    pairs = []
    for idx, pair in enumerate(data.get('suggested_pairs', []), start=1):
        seq1_id = pair.get('seq1_id')
        seq2_id = pair.get('seq2_id')
        if seq1_id not in by_id or seq2_id not in by_id:
            raise ValueError(f'Suggested pair {pair!r} refers to a sequence id not found in {path}.')

        seq1 = by_id[seq1_id]
        seq2 = by_id[seq2_id]
        pairs.append({
            'name': pair.get('name', f'real_pair_{idx}'),
            'x': seq1['sequence'],
            'y': seq2['sequence'],
            'seq1_id': seq1_id,
            'seq2_id': seq2_id,
            'seq1_label': seq1.get('organism', seq1.get('entry_name', seq1_id)),
            'seq2_label': seq2.get('organism', seq2.get('entry_name', seq2_id)),
        })

    if not pairs:
        raise ValueError(f'{path} must contain suggested_pairs or examples with x/y sequence fields.')
    return pairs


def run_real_examples(data_path=DEFAULT_REAL_EXAMPLES_PATH, out_dir: Optional[str] = None, match: int = 1, mismatch: int = -1, gap: int = -1) -> List[Dict]:
    rows = []
    for ex in load_real_example_pairs(data_path):
        nw = needleman_wunsch(ex['x'], ex['y'], match, mismatch, gap)
        hz = hirschberg(ex['x'], ex['y'], match, mismatch, gap)
        rows.append({
            'name': ex['name'],
            'seq1_id': ex['seq1_id'],
            'seq2_id': ex['seq2_id'],
            'seq1_label': ex['seq1_label'],
            'seq2_label': ex['seq2_label'],
            'len_x': len(ex['x']),
            'len_y': len(ex['y']),
            'nw_score': nw.score,
            'hz_score': hz.score,
            'same_score': nw.score == hz.score,
            'nw_valid': is_valid_alignment(nw.aligned_x, nw.aligned_y, ex['x'], ex['y']),
            'hz_valid': is_valid_alignment(hz.aligned_x, hz.aligned_y, ex['x'], ex['y']),
            'alignment_length': len(hz.aligned_x),
            'hirschberg_aligned_x': hz.aligned_x,
            'hirschberg_aligned_y': hz.aligned_y,
        })

    if out_dir is not None:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        _write_json(rows, out / 'real_examples_results.json')
    return rows


def _write_json(data, path: Path) -> None:
    with path.open('w', encoding='utf-8') as f:
        json.dump(data, f, indent=2)


def benchmark(lengths=None, replicates: int = 5, out_dir: str = 'outputs', match: int = 1, mismatch: int = -1, gap: int = -1, real_data_path=DEFAULT_REAL_EXAMPLES_PATH):
    if lengths is None:
        lengths = [20, 40, 80, 120, 160, 220]
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    for n in lengths:
        nw_times, hz_times = [], []
        nw_mems, hz_mems = [], []
        score_agree = []
        for r in range(replicates):
            x = random_dna(n, seed=1000 + n * 10 + r)
            y = random_dna(n, seed=2000 + n * 10 + r)

            nw_res, nw_t = time_seconds(needleman_wunsch, x, y, match, mismatch, gap)
            nw_res2, nw_mem = peak_memory_kib(needleman_wunsch, x, y, match, mismatch, gap)
            hz_res, hz_t = time_seconds(hirschberg, x, y, match, mismatch, gap)
            hz_res2, hz_mem = peak_memory_kib(hirschberg, x, y, match, mismatch, gap)

            nw_times.append(nw_t)
            hz_times.append(hz_t)
            nw_mems.append(nw_mem)
            hz_mems.append(hz_mem)
            score_agree.append(nw_res.score == hz_res.score == nw_res2.score == hz_res2.score)

        rows.append({
            'length': n,
            'nw_time_sec_mean': mean(nw_times),
            'hz_time_sec_mean': mean(hz_times),
            'nw_peak_kib_mean': mean(nw_mems),
            'hz_peak_kib_mean': mean(hz_mems),
            'all_scores_agree': all(score_agree),
        })

    # save csv manually
    import csv
    csv_path = out / 'benchmark_results.csv'
    with csv_path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    _plot(rows, out / 'runtime_plot.png', x_key='length', y1='nw_time_sec_mean', y2='hz_time_sec_mean', ylabel='Time (seconds)', title='Runtime vs. sequence length')
    _plot(rows, out / 'memory_plot.png', x_key='length', y1='nw_peak_kib_mean', y2='hz_peak_kib_mean', ylabel='Peak memory (KiB)', title='Peak memory vs. sequence length')

    val = run_validation(match, mismatch, gap)
    _write_json(val, out / 'validation_results.json')
    run_real_examples(data_path=real_data_path, out_dir=str(out), match=match, mismatch=mismatch, gap=gap)
    return rows, val


def _plot(rows, path: Path, x_key: str, y1: str, y2: str, ylabel: str, title: str):
    path = Path(path)
    try:
        import matplotlib
        if 'matplotlib.pyplot' not in sys.modules:
            matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except Exception as exc:
        warnings.warn(
            f'Could not generate {path.name}: matplotlib is unavailable or incompatible in this Python environment ({exc}).',
            RuntimeWarning,
        )
        return False

    try:
        x = [row[x_key] for row in rows]
        plt.figure(figsize=(6.0, 4.0))
        plt.plot(x, [row[y1] for row in rows], marker='o', label='Needleman-Wunsch')
        plt.plot(x, [row[y2] for row in rows], marker='o', label='Hirschberg')
        plt.xlabel('Sequence length')
        plt.ylabel(ylabel)
        plt.title(title)
        plt.legend(frameon=False)
        plt.tight_layout()
        plt.savefig(path, dpi=200)
        plt.close()
        return True
    except Exception as exc:
        warnings.warn(f'Could not generate {path.name}: {exc}', RuntimeWarning)
        return False
