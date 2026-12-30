# Experiment data and offline replay

Heat2D keeps measured samples, validation results and the scripts that interpret them together. Start with a [worked example](examples.md), then follow a study from its summary to its raw inputs. A new run measures your machine. Replaying the original records checks how a published number was calculated.

## Snapshot scope

This repository starts from a source snapshot. Short Git hashes in earlier reports and logs identify the original development revisions. The [build and verification profiles](ci.md), [worked examples](examples.md), [gallery](gallery/README.md) and archived data replays run from this tree without the earlier Git history.

Historical A/B collection needs the original baseline sources. This includes `cadence_run.py`, `tail_snapshot.py --build` and commands that use `git archive` or `git worktree` with an earlier revision. Those objects are absent here. Use the saved samples to check the reported calculations. For example, `python3 -B scripts/tail_snapshot.py evidence/hybrid-tail/snapshot` replays the stored comparison. New timings should identify the actual build and machine used.

## Inventory

Run from the repository root with Python 3.10+ and its standard library. The [inventory tool](../scripts/evidence_inventory.py) scans the local `evidence/` tree, including untracked files. The default command prints counts and writes nothing. Use fresh output names for the remaining commands.

```bash
python3 -B scripts/evidence_inventory.py
python3 -B scripts/evidence_inventory.py --csv scratch/inventory.csv
python3 -B scripts/evidence_inventory.py --group material-operator
```

This snapshot covers 64 study directories and seven loose files. The sizes count file contents before ZIP compression. Excluded from these numbers are Git history, directory overhead, builds and the separate documentation gallery.

| Primary role | Paths | Bytes | How to use them |
|---|---:|---:|---|
| `verification` | 148 | 1,408,721 | Check analytic errors, conservation, consistency and validation logs. Start with [convergence](../evidence/convergence.csv) and the [material heat balance](../evidence/material/balance.csv). |
| `performance` | 133 | 766,178 | Read selected summaries and effect estimates, e.g. [single-host scaling](../evidence/unified/summary.csv). Consult each protocol for its timing scope and baseline. |
| `records` | 1,449 | 91,165,778 | Retain samples, compressed traces, job configurations, environment details and supporting tables. Unrecognized files stay here pending review. |
| `derived` | 71 | 20,881,542 | Plot images, including 70 PNGs and one SVG. Reproduce figures from checked records where a plotter is available. Keep the original renderings for comparison. |
| `review` | 106 | 108,649 | Review repeated metadata and earlier build or diagnostic logs. Their original location may still matter. |
| **Total** | **1,907** | **114,330,868** | **109.03 MiB** |

The roles are conservative filename-based triage. Every file has one role. The CSV also records the first identical path by SHA-256 in `duplicate_of`, independently of its role. Sixteen sets have identical contents. Their 106 extra copies total 74,933 bytes, including some independently referenced validation tables. The savings from removing them would be below 0.1% of the tree.

The `group_test_refs` column lists Python tests that refer to the same top-level evidence name in literal paths. This catches 55 test files referencing 54 datasets. It deliberately overestimates dependencies inside a directory and can miss dynamically built paths, imported readers, shell scripts and documentation. An empty cell gives no clearance to remove a file.

## Example of a replay

The [immutable operator study](material-operator.md) retains per-call records, reference checks and timing metadata in ten files. The first command below checks the recorded group summaries against the underlying measurements. The plotting command additionally needs the dependencies in that study's instructions.

```bash
python3 -B scripts/material_operator_report.py
mkdir -p scratch
python3 -B scripts/material_operator_plot.py --data evidence/material-operator --out scratch/operator.png
```

Compare the result with the [stored rendering](../evidence/material-operator/performance.png). Differences in font versions or plotting libraries can affect pixels. Check the data first. Keep experimental reruns and regenerated reports outside `evidence/`.

## Lossless offline archive

Creating an archive is optional. These commands create a local ZIP with a `SHA256SUMS` manifest and all 1,907 files at their original relative paths. Creation verifies membership, file lengths and SHA-256 by streaming the archive back. The second invocation independently rereads the source tree and repeats the comparison. Neither operation extracts files. Existing outputs and output paths under `evidence/` are rejected.

```bash
python3 -B scripts/evidence_inventory.py --archive scratch/evidence.zip
python3 -B scripts/evidence_inventory.py --verify scratch/evidence.zip
```

To select studies or roles, repeat `--group` or `--category`. Selection uses a union within each option and the intersection across options. Pass the same selection to verification. For example, the following saves just the balance, interface and scale checks from the operator study.

```bash
python3 -B scripts/evidence_inventory.py --group material-operator --category verification --archive scratch/op-checks.zip
python3 -B scripts/evidence_inventory.py --group material-operator --category verification --verify scratch/op-checks.zip
```

The archive preserves paths and file contents. Packaging timestamps may change the hash of the ZIP itself. Verify against the matching source revision and retain the ZIP's own hash separately if distributing a copy.

## Possible future data bundles

The four largest studies together occupy **34,677,423 bytes** across 176 paths, about 30.3% of the data. They are candidates for **additional** downloadable bundles. Keep the complete studies in the checkout while offline tests depend on them.

| Study | MiB | Representative records | Offline test |
|---|---:|---|---|
| [Thread CPU time](mixed-cpu.md) | 10.31 | `profile/slices.csv.xz` and `replica/slices.csv.xz` | [CPU replay](../tests/mixed_cpu_records.py) |
| [Barrier arrival](mixed-barrier.md) | 7.75 | `first/steps.csv.gz` and `repeat/steps.csv.gz` | [Barrier replay](../tests/mixed_barrier_records.py) |
| [Delay propagation](mixed-wave.md) | 7.65 | `first/steps.csv.gz` and `repeat/steps.csv.gz` | [Wave replay](../tests/mixed_wave_records.py) |
| [Interrupt sampling](mixed-irq.md) | 7.36 | `host.csv.xz` and clock-alignment tables | [Interrupt replay](../tests/mixed_irq_records.py) |

Before moving anything out of the repository, record the source revision, inventory, checksums, data rights and dependency map. Rehearse restoration in an isolated checkout, rerun all affected readers and tests, and check links and figures. Preserve raw samples for negative results and keep all references needed for ordinary regression tests available offline. Moving files out of the working tree alone does not reduce previous Git objects.
