from __future__ import annotations
import json
from pathlib import Path
import argparse
from alignment import needleman_wunsch, hirschberg
from benchmark import benchmark, run_validation, run_real_examples


def cmd_demo():
    examples = [
        ('ACGTT', 'ACTT'),
        ('GATTACA', 'GCATGCT'),
    ]
    for idx, (x, y) in enumerate(examples, start=1):
        nw = needleman_wunsch(x, y)
        hz = hirschberg(x, y)
        print(f'Example {idx}')
        print('X:', x)
        print('Y:', y)
        print('NW score:', nw.score)
        print(nw.aligned_x)
        print(nw.aligned_y)
        print('Hirschberg score:', hz.score)
        print(hz.aligned_x)
        print(hz.aligned_y)
        print('-' * 40)


def cmd_validate(out_dir: str):
    rows = run_validation()
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    with (out / 'validation_results.json').open('w', encoding='utf-8') as f:
        json.dump(rows, f, indent=2)
    print(json.dumps(rows, indent=2))


def cmd_real(out_dir: str, real_data_path: str):
    rows = run_real_examples(data_path=real_data_path, out_dir=out_dir)
    print('Saved real example results to', out_dir)
    print(json.dumps(rows, indent=2))


def cmd_benchmark(out_dir: str, real_data_path: str):
    rows, val = benchmark(out_dir=out_dir, real_data_path=real_data_path)
    print('Saved benchmark results to', out_dir)
    print(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['demo', 'validate', 'real', 'benchmark'])
    parser.add_argument('--out_dir', default='outputs')
    parser.add_argument('--real_data_path', default='data/real_examples_insulin.json')
    args = parser.parse_args()
    if args.mode == 'demo':
        cmd_demo()
    elif args.mode == 'validate':
        cmd_validate(args.out_dir)
    elif args.mode == 'real':
        cmd_real(args.out_dir, args.real_data_path)
    else:
        cmd_benchmark(args.out_dir, args.real_data_path)
