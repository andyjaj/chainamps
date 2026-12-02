# CXSparse allocation-width regression

From the repository root:

```sh
python3 tests/test_cxsparse_allocator_width.py
```

Only Python 3 and a C++11 compiler are needed. `CXX` or `--cxx` selects the
compiler. No TBB or numerical libraries are required for this test.

This is a **recording-allocator test**. It extracts the actual `reduce_sparse`
constructor from `sparse_interface.cpp`, compiles it unchanged with small test
doubles, and checks the requested element counts and element widths for both
result arrays. The cases are 17, 2^31−1, 2^31, 2^31+1, 4,240,446,912, and
2^32+17. Only the matrix metadata and one-byte pointer placeholders are
allocated; the matrix values are never accessed.

With CXSparse's default generic-name mapping, `cs_malloc` selects the int32
allocator even though `Sparseint` and the `cs_cl` matrix fields are 64-bit.
The test's negative control restores the original two `cs_malloc` calls in
that same constructor and verifies that it fails. For example, on the tested
compiler, 4,240,446,912 arrives as −54,520,384 through the generic allocator.
The fixed constructor sends the original count to `cs_cl_malloc`.

An unmodified upstream source file can also be tested directly:

```sh
python3 tests/test_cxsparse_allocator_width.py --source original_sparse_interface.cpp
```

That command must fail. The test also rejects remaining generic allocator or
free spellings in the tested production file. It does not change CXSparse
headers, sparse index types, BLAS/ARPACK integer types, or threading settings.
It does not prove that a real large allocation will succeed, replace a normal
build/numerical smoke test, or reproduce previously reported large-memory runs.
