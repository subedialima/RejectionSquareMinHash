# Square-Rejection MinHash: A Bounded Rejection Sampling Scheme for Shape Similarity Search

Square-Rejection MinHash, or **SR-MinHash**, is a geometry-aware locality-sensitive hashing framework for approximate top-(k) similarity search over polygon datasets.

Unlike conventional MinHash methods that first convert polygons into high-dimensional binary or weighted occupancy vectors, SR-MinHash operates directly on polygon geometry. For each hash dimension, it generates a shared collection of square regions and performs bounded rejection sampling within those regions. The resulting signatures are used for LSH-based candidate generation, followed by exact geometric Jaccard refinement.

The implementation is written in C++20 and uses the GEOS geometry library for polygon operations and exact similarity computation. MPI is used to distribute large polygon datasets across multiple processes.

## Method Overview

For each hash dimension, SR-MinHash performs the following steps:

1. Generate an ordered collection of square regions over the global minimum bounding rectangle.
2. Use fixed random seeds so that database and query polygons share the same square regions and point-sampling streams.
3. Quickly discard square regions that do not intersect the polygon.
4. Uniformly sample points within each remaining square.
5. Stop sampling a square when a point falls inside the polygon or when the maximum number of attempts is reached.
6. Select the square with the smallest successful rejection-sampling attempt.
7. Use the resulting signatures as keys in multiple LSH hash tables.
8. Refine the retrieved candidates using exact geometric Jaccard distance.

The geometric Jaccard similarity between polygons (P) and (Q) is

[
J(P,Q)=
\frac{\operatorname{Area}(P\cap Q)}
{\operatorname{Area}(P\cup Q)}.
]

The corresponding distance used for nearest-neighbor ranking is

[
d_J(P,Q)=1-J(P,Q).
]

## Features

* Approximate top-(k) similarity search for polygons
* Direct geometry-based signature generation
* Square-region rejection sampling
* Bounded rejection sampling for predictable runtime
* Fixed random seeds for deterministic experiments
* Fast square–polygon intersection filtering
* LSH-based candidate generation
* Exact geometric Jaccard refinement using GEOS
* MPI-based parallel processing
* Exact brute-force search for ground-truth evaluation
* Candidate-pruning and runtime measurements
* Support for large real-world polygon datasets

## Repository Structure

```text
RejectionSquareMinHash/
└── RejectionSquareMinHash/
    └── geometric-ANN-main/
        └── src/
            ├── main.cpp
            ├── query.cpp
            ├── query.h
            ├── geoutil.cpp
            ├── geoutil.h
            ├── brute_force.cpp
            ├── mpi.cpp
            ├── mpi_gis.cpp
            ├── mpi_gis.h
            ├── parse_geodata.cpp
            ├── parse_geodata.h
            ├── thread.cpp
            ├── thread.h
            ├── util.cpp
            ├── util.h
            ├── geos.h
            ├── geos_c.h
            ├── lib/
            └── makefile
```

The main source files have the following roles:

* `main.cpp`: initializes MPI, reads the database and query polygons, runs SR-MinHash and brute-force search, merges distributed results, and computes evaluation metrics.
* `geoutil.cpp`: implements geometric operations, exact Jaccard distance, square generation, and SR-MinHash signature generation.
* `query.cpp`: constructs the LSH tables, generates database and query signatures, retrieves candidates, and performs exact refinement.
* `brute_force.cpp`: computes exact top-(k) neighbors for ground-truth evaluation.
* `mpi_gis.cpp`: partitions the database file among MPI processes.
* `parse_geodata.cpp`: reads polygon identifiers and WKT geometries.
* `makefile`: compiles the implementation and produces the `spjoin` executable.

## Dependencies

The implementation requires:

* A C++20-compatible compiler
* MPI, with OpenMPI recommended
* GEOS with the reentrant C API
* POSIX threads
* GNU Make

The implementation has been developed using GEOS 3.12 or later.

## Building

Move to the source directory:

```bash
cd RejectionSquareMinHash/geometric-ANN-main/src
```

Compile the program:

```bash
make clean
make
```

The build produces the executable

```text
spjoin
```

### Portable Makefile Configuration

The current makefile uses system-specific paths:

```make
CC = /usr/bin/mpicxx
IFLAGS = -I/usr/include
LFLAGS = -L/usr/lib/x86_64-linux-gnu -lgeos_c -lpthread
```

On another system, the compiler definition can usually be replaced with

```make
CC = mpicxx
```

The include and library paths must also be updated if GEOS is installed in a nonstandard location.

For an optimized experiment build, the compiler flags can be changed from

```make
CFLAGS = -std=c++20 -g -O0 -Wall
```

to

```make
CFLAGS = -std=c++20 -O3 -Wall
```

All reported runtime experiments should use the same compiler, optimization level, GEOS version, MPI version, and number of MPI ranks.

## Input Format

The database and query files use a tab-separated format. Each line currently requires three fields:

```text
polygon_id<TAB>WKT_geometry<TAB>metadata
```

Example:

```text
1	POLYGON((0 0,10 0,10 10,0 10,0 0))	0
2	POLYGON((2 2,8 2,8 8,2 8,2 2))	0
```

The first field is the unique polygon identifier.

The second field is the polygon in WKT format.

The final field is retained for compatibility with the dataset format but is not used by the current polygon parser.

Both the database and query files must follow the same format.

Invalid polygons are passed through `GEOSMakeValid`. Geometries that cannot be repaired or are not polygons are skipped.

## Running

Run the implementation using MPI:

```bash
mpirun -n <num_processes> ./spjoin <database_file> <query_file> <k>
```

Example:

```bash
mpirun -n 56 ./spjoin data/input.wkt data/query.wkt 10
```

The arguments are:

* `<num_processes>`: number of MPI processes
* `<database_file>`: indexed polygon dataset
* `<query_file>`: query polygon dataset
* `<k>`: number of nearest neighbors returned per query

The database file is divided among the MPI ranks. Each rank constructs a local LSH index and evaluates the query polygons against its assigned database partition. Rank 0 combines the local results and retains the global top-(k) neighbors.

## Output Configuration

The current implementation contains machine-specific output paths in `main.cpp`. Before running on another system, replace paths such as

```text
/home/asbmr/RejectionSquareHash/geometric-ANN-main/data/
```

with a directory available on the target system.

The following outputs are generated:

```text
LSH_results_rank_<rank>.txt
BFquery_results_rank_<rank>.txt
comparisonResults.csv
```

The output directory must exist before execution.

A portable alternative is to define one output directory near the beginning of `main.cpp`:

```cpp
const std::string outputDirectory = "../data/";
```

The same variable should then be used for all LSH, brute-force, and evaluation output files.

## Reproducibility Configuration

The current implementation stores several experimental parameters directly in the source code. These values must be reported and kept unchanged when reproducing an experiment.

| Parameter                                    |         Current default | Source location |
| -------------------------------------------- | ----------------------: | --------------- |
| Number of LSH tables                         |                       8 | `query.cpp`     |
| Hash length                                  |                       5 | `main.cpp`      |
| Number of square regions per hash dimension  |                     512 | `geoutil.cpp`   |
| Maximum rejection attempts                   |                     256 | `geoutil.cpp`   |
| Target occupancy parameter (\rho)            |                     0.1 | `geoutil.cpp`   |
| Grid size used by the legacy sketch pipeline |                      25 | `main.cpp`      |
| Base random seeds                            | 100, 360, 550, 880, 400 | `query.cpp`     |
| Hash-table seed offset                       |              (123h+17i) | `query.cpp`     |
| Default median polygon area                  |                     1.0 | `geoutil.cpp`   |

For hash table (h) and hash dimension (i), the current table-specific seed is generated as

[
\text{seed}_{h,i}
=================

\text{baseSeed}_{i\bmod |\mathcal S|}
+123h+17i,
]

where (\mathcal S) is the base-seed collection.

The square side length is computed using

[
s=
\sqrt{\frac{A_{\mathrm{med}}}{\rho}},
]

where (A_{\mathrm{med}}) is the median polygon area and (\rho) controls the expected square occupancy.

Before running a dataset, `GLOBAL_MEDIAN_POLY_AREA` in `geoutil.cpp` should be set to the median polygon area for that dataset. The same value must be used by all MPI ranks.

For complete reproducibility, report:

* dataset name and preprocessing procedure;
* database and query polygon counts;
* median polygon area;
* global MBR;
* value of (\rho);
* number of square regions;
* maximum rejection attempts;
* hash length;
* number of LSH tables;
* complete base-seed list;
* number of MPI ranks;
* compiler and optimization flags;
* GEOS and MPI versions;
* hardware configuration.

## Important Signature Configuration

The core SR-MinHash routine packs the selected square index and rejection-attempt count into one unsigned integer:

```text
packed_signature = square_index || attempt_count
```

The current compatibility wrapper extracts only the square index before inserting the signature into the existing LSH pipeline.

To evaluate the complete SR-MinHash signature, the same packed square-and-attempt representation must be retained consistently during both database indexing and query hashing. Database and query signatures must use identical square collections, square ordering, random seeds, and point-sampling streams.

## Datasets

Experiments can be conducted using publicly available polygon datasets from repositories such as UCR STAR.

The datasets are not included in this repository because of their size. Database and query files must be downloaded and converted to the tab-separated WKT format described above.

For each dataset, record the exact download source, version or retrieval date, filtering procedure, invalid-geometry handling, query-sampling seed, and database/query split.

## Evaluation

The implementation evaluates SR-MinHash using exact brute-force geometric Jaccard search as ground truth.

The reported measurements include:

* Recall@(k)
* Exact Jaccard refinement time
* Signature-generation time
* LSH query time
* Brute-force query time
* Number of refined candidates
* Total possible comparisons
* Candidate-pruning ratio
* False-positive rate
* Mean squared error of matched neighbor distances

The candidate-pruning ratio is computed as

[
\text{Pruning}
==============

1-
\frac{\text{number of refined candidates}}
{\text{number of possible comparisons}}.
]

Exact nearest neighbors are ranked using geometric Jaccard distance:

[
d_J(P,Q)
========

1-
\frac{\operatorname{Area}(P\cap Q)}
{\operatorname{Area}(P\cup Q)}.
]

## Citation

When using this code, please cite the corresponding SR-MinHash paper:

```bibtex
@misc{srminhash,
  title  = {Square-Rejection MinHash: A Bounded Rejection Sampling Scheme for Shape Similarity Search},
  author = {Subedi, Alima and Arifuzzaman, Md and Puri, Satish},
  note   = {Manuscript under review}
}
```

The citation information should be updated after publication.

## License

Add the appropriate open-source license before distributing or reusing the implementation. A `LICENSE` file should be placed at the repository root.
