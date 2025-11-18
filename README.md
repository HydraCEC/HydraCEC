# HydraCEC

An Efficient Parallel Combinational Equivalence Checking (CEC) Solver.


## Build

```bash
chmod +x build.sh run.sh
./build.sh
```

The executable will be placed in `build/bin/HydraCEC`.  


## Run

```bash
./run.sh <aiger-file> [thread_num] [mode]
```

- `aiger-file`: path to the miter in AIGER format (mandatory)
- `thread_num`: number of worker threads
- `mode`: HydraCEC solver configuration (`0` = basic, `1` = advanced; default `1`)

The solver prints whether the two circuits are equivalent.


## Structure

```
├── build.sh / run.sh              # helper scripts
├── CMakeLists.txt                 # top-level project file
├── src/                           # HydraCEC sources
├── third_party/kissat-sc24/       # A SAT solver
└── README.md                      # documentation
```
