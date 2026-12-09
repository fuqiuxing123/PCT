# PCT Table Generation and Discrete Gaussian Sampling Verification
This repository contains the source code for generating the probability conversion table (matrix K) and verifying discrete Gaussian sampling results.

## Files
- `PCT_generate.cpp`: Generate the probability conversion matrix K (PCT table).
- `PCT_gauss.cpp`: Perform discrete Gaussian sampling and verify the sampling results against the PCT table.

## Dependencies
The code relies on the Boost Multiprecision library (version `boost_1_90_0`):
- `boost/multiprecision/cpp_bin_float.hpp`
- `boost/multiprecision/cpp_int.hpp`

## Compilation
Make sure Boost 1.90.0 is properly installed and the header path is configured in your compiler.

Example compile command (GCC):
```bash
g++ PCT_generate.cpp -o PCT_generate -I/path/to/boost_1_90_0/include
g++ PCT_gauss.cpp -o PCT_gauss -I/path/to/boost_1_90_0/include
