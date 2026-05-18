# Memory-Efficient Global Sequence Alignment

This project compares two **exact global alignment** methods:
- **Needleman–Wunsch** (full DP table baseline)
- **Hirschberg** (linear-space exact alternative)

The project focuses on three evaluation dimensions:
1. **Correctness / score consistency**
2. **Runtime scaling**
3. **Memory scaling**

## Files
- `alignment.py` — core implementations of Needleman–Wunsch and Hirschberg
- `benchmark.py` — validation, runtime benchmark, and memory benchmark
- `main.py` — simple entry point
- `project_notebook.ipynb` — notebook version of the workflow
- `report_template.docx` — template for the final project report

## Requirements
Install dependencies with:

```bash
python -m pip install -r requirements.txt
```

If you are using VS Code / Jupyter, install into the same Python shown by the
notebook kernel:

```python
import sys
!{sys.executable} -m pip install -r requirements.txt
```

The only required project dependency is `matplotlib>=3.8`, which will install a
compatible `numpy` dependency. If the notebook kernel uses a different Python
than your terminal, installing packages in the terminal alone may not fix
notebook import errors.

## Quick start
From the project directory that contains `main.py`, run:

Run a short demo:

```bash
python main.py demo
```

Run validation examples:

```bash
python main.py validate --out_dir outputs
```

Run the real insulin examples:

```bash
python main.py real --out_dir outputs
```

Run runtime + memory benchmarks:

```bash
python main.py benchmark --out_dir outputs
```

This will produce:
- `outputs/benchmark_results.csv`
- `outputs/runtime_plot.png`
- `outputs/memory_plot.png`
- `outputs/validation_results.json`
- `outputs/real_examples_results.json`

If matplotlib or one of its binary dependencies is broken in the active Python
environment, the benchmark data and JSON outputs are still written and the plot
step reports a warning instead of stopping the run.

## Notebook workflow
Open `project_notebook.ipynb` in VS Code or Jupyter and select the same Python
environment where you installed `requirements.txt`. Then choose "Run All".

The first notebook cell finds the project folder whether the kernel starts in
this directory or its parent. The notebook runs:

1. a short demo alignment,
2. validation examples,
3. real insulin examples from `data/real_examples_insulin.json`,
4. synthetic runtime and memory benchmarks.

## Suggested report structure
1. Introduction
2. Methods
3. Validation / Benchmarking Results
4. Conclusion + Future Work
