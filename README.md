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

src/
main.c
csr_matrix.c
csr_operations.c
csr_utils.c

include/
csr_matrix.h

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
