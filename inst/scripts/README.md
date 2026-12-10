# Calibration of the memory model of GSVA

GSVA sizes the blocks of its calculations, and estimates the memory that they
require, so that they stay within the maximum main memory given by the
argument `maxmem`. This memory model relies on constants estimated from the
peak memory of the calculations measured on single-cell data, on macOS, on
Linux and on the nodes of a computer cluster with SLURM. They are defined in
`.memory_model_defaults`, in the file `R/memory_model.R` of the package, each
one with how it was measured.

The scripts in this directory measure those peaks again, to estimate the
constants anew when the hardware or the software, such as R itself or the
packages HDF5Array, SparseArray or DelayedArray, may have changed them. Any
constant can be replaced, without installing GSVA again, with the option
`GSVA.memorymodel`, a list with the same structure as `.memory_model_defaults`
or part of it, e.g.:

```r
options(GSVA.memorymodel=list(memfractionR=0.65,
                              stepfactors=list(colranks=list(sparsedisk=list(workfactor=15)))))
```

New constants should only be adopted after the sweep of memory budgets of
`validate_maxmem_sweep.sh`, run with a hard memory limit (`-l`), completes all
its runs. On a computer cluster with SLURM, `validate_maxmem_sweep_slurm.sh`
runs the same sweep with each run in a job whose memory is its budget, which
SLURM enforces as the hard memory limit only when its control groups constrain
the memory of the jobs (`ConstrainRAMSpace=yes` in `cgroup.conf`), see the
header of the script for how to check it; otherwise the sweep does not
validate the model. Its jobs run under `benchmemtime`, which samples their
memory there, since it usually can't create a control group of its own in the
jobs of SLURM, see below.

## Setup

The scripts run from a calibration directory with a copy of this one, where
they write the data in `data` and the results in `results`:

```sh
cp -R "$(Rscript -e 'cat(system.file("scripts", package="GSVA"))')" gsvacalib
cd gsvacalib
mkdir -p results
Rscript prepare_calibration_data.R --dense
```

`prepare_calibration_data.R` fetches the 1.3 million brain cells of the
TENxBrainData package through ExperimentHub, filters and normalizes them with
the scrapper package, and writes the log-counts in the compressed sparse column
(CSC) layout of 10x Genomics and, with `--dense`, also in a dense HDF5 dataset,
which takes about two hours and 26 GB of disk space more. It also downloads
the M8 collection of mouse cell type signatures of MSigDB.
`prepare_sparse_dense_data.R` writes, from the dense dataset, the genes with
the fewest nonzero values in another dense dataset with the same chunks,
about 3% of nonzero values instead of 17.6%, whose reading takes more memory
per nonzero value, to validate `densereadfactor`.

The peak memory of a process and its parallel workers is measured with
`benchmemtime`, see below, which must be installed first. Runs should not
share the machine with other memory-intensive processes, and the scripts run
one calibration run at a time.

## Constants and scripts

| Constant | Script | Estimation |
|---|---|---|
| `memfractionR` | `validate_maxmem_sweep.sh` | Ratio of the peak memory allocated by R (`R_MEM_*`, one core) to the peak memory of the process (`GRP_ANON_*`), with a margin |
| `procextramem` | `validate_maxmem_sweep.sh` | Memory outside R of each forked worker processing blocks read from disk (`ondisk=yes`): increase of the peak memory with the number of cores at the same budget, beyond the memory of the blocks |
| `stepfactors$*$forkcopy` | `measure_step_memory_forked.sh` | Increase of the peak memory with each forked worker at the same budget, with the input in main memory, beyond `procextramem`, relative to the memory of the main R process including its data |
| `stepfactors` with input in main memory | `measure_step_memory_forked.sh` | Peak memory of one worker at budgets just above GSVA's estimate, which must stay within them |
| `stepfactors$*$sparsedisk` | `measure_map_reduce_jobs.sh` | Peak memory of the jobs of `gsvaMap()` (`MaxRSS` of the accounting of SLURM) relative to the sparse size of their blocks |
| `sparsereadbytes` | `measure_sparse_read_memory.sh` | Increase of the peak memory of the process while reading one block of columns as sparse from the CSC layout, per nonzero value of the block (`bytes_nz`) |
| `densereadfactor` | `measure_sparse_read_memory.sh` | The same from the dense HDF5 dataset, whose chunks are decompressed into their dense form, relative to the size of the dense form of the block (`bytes_nz` / `dense_nz`) |
| `maxparloaddensity` | `measure_input_load_time.R` | Fraction of nonzero values at which reading in parallel as sparse, whose time grows with the size of the sparse blocks, takes as long as reading as dense in one process |
| `diskreadmem` | `measure_disk_read_memory.R` | Increase of the peak memory of one process running a step on 40 blocks read from disk, without parallel workers, above its memory before the first block, in the column ranks, where it is the largest, less the increase of the memory allocated by R (`R_USED`) |
| `maxblockvalues` | `measure_block_width_time.R` | Number of values of the blocks of input data on disk, of forced widths, with which the time of every step stays close to the shortest one, with 100,000 and 1 million cells |
| all | `validate_maxmem_sweep.sh -l`, or `validate_maxmem_sweep_slurm.sh` | Every run within a hard memory limit equal to its budget must complete |

`newprocmem`, `dgcassembly` and `plagedelayedextra` were
measured in ad hoc runs and have no script yet.

When the input stored in chunks of several columns, such as a dense HDF5
dataset, is read into main memory, `validate_maxmem_sweep.sh` also gives, in
its last columns, how the memory model planned that reading: its number of
blocks (`LOAD_BLOCKS`), the memory left for it (`LOAD_AVAIL`), the memory of
each block while it is read (`LOAD_BLOCKMEM`), the memory reserved for the R
processes of all the workers (`LOAD_PROCMEM`), in KiB, and the number of
workers reading the blocks at the same time (`LOAD_WORKERS`), which is
`(LOAD_AVAIL - LOAD_PROCMEM) / LOAD_BLOCKMEM`, at least 1 and at most the
number of cores and of blocks. They are NA when the input is not read this
way.

`plot_maxmem_sweep.R` plots the peak memory and the time of a sweep against
the memory budgets, and `plot_memory_time.R` against the number of cells.
`compare_map_reduce_jobs.R` compares the runs of `measure_map_reduce_jobs.sh`,
which must be adapted to the partitions of the cluster, see the header of each
script.

## Examples

```sh
# peaks of each step with 1 to 24 forked workers on 100,000 cells in memory
./measure_step_memory_forked.sh mylib 100000 1,4,12,24 120G \
    norm_ecdf,norm_clr,ranks,scores 8G,16G,32G,64G > results/step_memory_forked_mylib.out

# sweep of memory budgets on one million cells read from disk, with 10 cores
./validate_maxmem_sweep.sh -l data/TENxBrainDataMouseE18_processed_csc.sce \
    data/m8.all.v2025.1.Mm.symbols.gmt 1000000 1 1000000 yes 16G,32G,64G,128G 10 \
    > results/maxmem_sweep_1M.csv
Rscript plot_maxmem_sweep.R results/maxmem_sweep_1M.csv results/maxmem_sweep_1M.png

# the same on a computer cluster with SLURM, on the dense dataset of the genes
# with the fewest nonzero values loaded into main memory, with 6 cores
Rscript prepare_sparse_dense_data.R 0.06 300000
./validate_maxmem_sweep_slurm.sh -p normal -t 02:00:00 mylib \
    data/TENxBrainDataMouseE18_processed_dense_sparsegenes.sce \
    data/m8.all.v2025.1.Mm.symbols.gmt 100000 100000 300000 no 4G,6G,8G,12G,16G 6

# memory per nonzero value of reading blocks of 5,000 and 50,000 columns
./measure_sparse_read_memory.sh mylib csc,dense 5000,50000 3 \
    > results/sparse_read_memory_mylib.out

# time of loading the input in one process and with 6 workers
Rscript measure_input_load_time.R 100000 6 3

# memory outside R of one process over the first 40 blocks of each step on one
# million cells read from disk, one step per R process
for step in norm ranks scores; do
    Rscript measure_disk_read_memory.R 1000000 $step 40 10 \
        > results/disk_read_memory_1e6_$step.csv
done

# time of each step with blocks of forced widths read from disk, with 10 workers
Rscript measure_block_width_time.R 100000 250,500,1000,2500,5000,10000 3 10 \
    > results/block_width_time_1e5.csv
```

## Memory profiler

The scripts measure the memory with
[benchmemtime](https://github.com/rcastelo/benchmemtime), derived from
[cgmemtime](https://github.com/gsauthof/cgmemtime), which reports the peak
memory of a command together with all its descendant processes, such as the
parallel workers of R, on Linux and macOS, samples it to find the peak of each
step, and can kill the command when it exceeds a hard memory limit, as a
workload manager would do. It is a separate program, which is neither
distributed nor used by GSVA itself, and is installed with:

```sh
git clone https://github.com/rcastelo/benchmemtime
make -C benchmemtime && make -C benchmemtime check
make -C benchmemtime install PREFIX=~/.local   # or copy it into the PATH
```

The scripts use the `benchmemtime` in the `PATH`, or the one given by the
environment variable `GSVA_MEMTIME`, and report the method with which it
measures the memory. On Linux, it measures the memory of a control group
(cgroup) version 2 of its own, exactly, and otherwise, e.g., in the jobs of
SLURM, samples the
[proportional set size (PSS)](https://en.wikipedia.org/wiki/Proportional_set_size)
of the processes; on macOS, it samples their physical footprint. The sampled
peaks can be a few percent lower than the exact one, so the constants of the
memory model are best estimated on Linux with cgroups version 2, see the README
file at the benchmemtime [repo](https://github.com/rcastelo/benchmemtime).
