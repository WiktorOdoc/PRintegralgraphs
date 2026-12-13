# Integral Graph Search

This project searches for connected integral graphs with 16 vertices and 96 edges. It includes a sequential implementation and parallel implementations using OpenMP and CUDA.

## Hardware

### Sequential and OpenMP

- OS: Arch Linux (virtual machine)
- CPU: Intel Core i5-10400F at 2.90 GHz
- Available CPU cores/threads: 6/6
- RAM: 6 GB

### CUDA

- OS: Ubuntu Linux (remote desktop)
- GPU: NVIDIA GeForce GTX 1080
- CUDA cores: 2,560
- Maximum threads per block: 1,024
- Warp size: 32
- GPU memory: 8 GB

## Generating graphs

For quick generation while benchmarking the filtering algorithms, use `genrang` with Nauty's `gnk` model:

```sh
./genrang -g -e96 16 100000000 -S0 | ./sito
```

To search a larger part of the graph space efficiently, use Nauty's `geng`. It avoids isomorphic duplicates, so it produces far fewer graphs than `genrang`, which generates labelled graphs.

```sh
geng -c 16 96 2>/dev/null | head -n 100000000 | ./sito
```

For filtering-only performance tests, save a batch of graphs to a file. This separates graph generation from filtering and prevents generation from becoming a bottleneck, especially during parallel runs. Generation can be split across multiple `geng` processes. For example, run six processes:

```sh
geng -c 16 96 0/1000 2>/dev/null | head -n 100000000 > graphs_0.g6 &
geng -c 16 96 1/1000 2>/dev/null | head -n 100000000 > graphs_1.g6 &
geng -c 16 96 2/1000 2>/dev/null | head -n 100000000 > graphs_2.g6 &
geng -c 16 96 3/1000 2>/dev/null | head -n 100000000 > graphs_3.g6 &
geng -c 16 96 4/1000 2>/dev/null | head -n 100000000 > graphs_4.g6 &
geng -c 16 96 5/1000 2>/dev/null | head -n 100000000 > graphs_5.g6 &
wait
```

## OpenMP implementation

The program accepts the maximum number of graphs to check, the input batch size (optional; default: 1), and the number of iterations assigned to a thread at a time. It prints found graphs to stdout and reports progress to stderr after every million graphs checked.

### Compile

```sh
gcc -O3 IGomp.c -o IGomp.o -fopenmp -lm
```

### Run

```sh
time ./IGomp.o 100000000 8192 64 < graphs.g6
```

## CUDA implementation

The program accepts the maximum number of graphs to check, the number of blocks (default: 256), and the number of threads per block (default: 1,024).

### Compile

```sh
nvcc -O3 IGcuda.cu -o IGcuda.o
```

### Run

```sh
time ./IGcuda.o 5000000 < graphs.g6
```

## Results

Compared with the sequential version, the OpenMP version was **5.63 x** faster and the CUDA version was **23.1 x** faster.

| Measure | Count |
| --- | ---: |
| Unlabelled graphs for n = 16, k = 96  | 74,126,259,731 |
| Connected graphs for n = 16, k = 96  | 74,126,259,848 |
| Previously known integral graphs  | 14 |
| Graphs searched in this project | about 5,200,000,000 |
| Newly found connected integral graphs | 0 |

Assuming graph generation adds no delay, searching the full graph space with CUDA would take approximately **47.5 hours**. With OpenMP, it would take approximately **194.8 hours**.
