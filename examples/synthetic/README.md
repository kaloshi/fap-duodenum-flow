# Synthetic example

`make_synthetic_data.py` creates **random, invented data** in the file formats of the pipeline: 18 invented donors (codes 9901–9918), two tissues, three runs per panel. Cell types have random frequencies, markers are
drawn from two normal distributions, and clinical values are drawn independently of the cells. The data do not imitate any measurement; results have no meaning.

```bash
bash examples/synthetic/run_smoke_test.sh /path/to/empty/folder
```

The test runs every script from the artefact clusters (NK/T) and stage 1 (MAC) to figures, tables and additional analyses, including the R checks, and prints `ok` or `FAILED` for each. `ok` of an R check (`tests/`) means that all compared values are within the tolerance. Logs are in `logs/`.

Not covered are unmixing, reading of FlowJo workspaces (with the steps that depend on them) and the residual-spillover page. The analyst decisions are replaced by a rule (`auto_decisions.py`) or by the meaningless example labels.

The folder is also a template for your own data: compare names and columns in `data/`, `ref/` and `work/` with your files.
