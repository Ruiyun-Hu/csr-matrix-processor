# CSR Matrix Engine in C

## Overview

This project implements a Compressed Sparse Row (CSR) matrix engine in C.

It supports dynamic construction of sparse matrices from triplets,
efficient row-based storage, and a set of matrix manipulation operations
including row/column copy, swap, delete, scaling, and element updates.

The system reads two matrices (initial and target) and applies a sequence
of transformation instructions until they match.

## Features

- CSR sparse matrix representation
- Dynamic memory management using malloc/realloc
- Triplet-based matrix construction
- Row and column operations
- Matrix comparison logic
- Multi-stage instruction interpreter
- Optimized printing for small dense-like cases

## Technical Highlights

- Manual memory management
- In-place data shifting
- Row pointer maintenance
- qsort with custom comparator
- Modular system design
- Time/space efficiency tradeoffs

## Project Structure

csr-matrix-engine/
├── src/
│ ├── main.c # program entry point
│ ├── csr_matrix.c # core CSR construction & memory management
│ ├── csr_operations.c # matrix manipulation operations
│ └── csr_utils.c # helper and utility functions
│
├── include/
│ └── csr_matrix.h # struct definitions and function prototypes
│
├── Makefile # build configuration
├── README.md # project documentation
└── docs/
└── sample_input.txt # example input

## How to Compile

Build the project using:

make

Run the program:

./csr

## Key Concepts Demonstrated

- Sparse data structures
- Pointer arithmetic
- Dynamic array resizing
- CSR internal invariants
- Instruction parsing and execution engine

## Author

Ruiyun Hu  
University of Melbourne
