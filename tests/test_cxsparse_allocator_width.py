#!/usr/bin/env python3
"""Recording-allocator regression for the production reduce_sparse constructor.

Needs only Python 3 and a C++11 compiler, not CXSparse, TBB, BLAS or large RAM.
The constructor is extracted from sparse_interface.cpp and compiled unchanged
against recording allocators. This checks the real allocation call sites, not
a copied implementation of the constructor or a multi-gigabyte allocation.
"""
import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def constructor(source):
    pattern = (r'reduce_sparse\(const cs_cl\* lhs,const cs_cl\* rhs,'
               r'Sparseint\* ans_col_ptrs,bool NoSort\)[^{]*\{.*?\n    \}')
    match = re.search(pattern, source, re.S)
    if not match:
        raise RuntimeError('reduce_sparse constructor changed; review this test extraction')
    return match.group()


PREFIX = r'''
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <new>

// Recording test doubles, not the installed CXSparse implementation.
typedef int64_t Sparseint;
struct cs_cl {
    int64_t nzmax, m, n, *p, *i;
    std::complex<double>* x;
    int64_t nz;
};
static int64_t counts[2];
static size_t widths[2];
static unsigned calls = 0, narrow_calls = 0;
static void* record(int64_t n, size_t size) {
    if (calls >= 2) std::abort();
    counts[calls] = n; widths[calls++] = size;
    // The constructor stores these pointers but never dereferences them.
    void* p = std::malloc(1);
    if (!p) throw std::bad_alloc();
    return p;
}
static void* cs_cl_malloc(int64_t n, size_t size) { return record(n, size); }
static void* cs_di_malloc(int32_t n, size_t size) {
    ++narrow_calls;
    return record(n, size);
}
static void* cs_cl_calloc(int64_t n, size_t size) {
    // Only the tiny cs_cl metadata object is actually allocated.
    if (n != 1 || size != sizeof(cs_cl)) std::abort();
    void* p = std::calloc(1, size);
    if (!p) throw std::bad_alloc();
    return p;
}
// Default generic CXSparse mapping when CS_LONG/CS_COMPLEX are not defined.
#define cs_malloc cs_di_malloc
struct reduce_sparse {
    const cs_cl *lhs_, *rhs_;
    bool NoSort_;
    cs_cl* ans_;
'''

SUFFIX = r'''
};
int main() {
    const int64_t cases[] = {
        17LL, 2147483647LL, 2147483648LL, 2147483649LL,
        4240446912LL, 4294967313LL
    };
    bool failed = false;
    for (const int64_t n : cases) {
        calls = 0;
        cs_cl a = {}, b = {};
        a.m = 1; b.n = 0;
        int64_t column_totals[] = {n};
        reduce_sparse r(&a, &b, column_totals, false);
        if (calls != 2 || counts[0] != n || counts[1] != n) {
            std::fprintf(stderr, "COUNT NARROWED: requested=%lld received=%lld,%lld\n",
                         (long long)n, (long long)counts[0], (long long)counts[1]);
            failed = true;
        }
        if (widths[0] != sizeof(Sparseint) ||
            widths[1] != sizeof(std::complex<double>) || r.ans_->nzmax != n)
            failed = true;
        std::free(r.ans_->i); std::free(r.ans_->x); std::free(r.ans_);
    }
    if (failed || narrow_calls) return 1;
    std::puts("PASS: six counts reach cs_cl_malloc unchanged, including 4240446912; no 32-bit allocator calls");
    return 0;
}
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=ROOT / 'sparse_interface.cpp',
                        help='source to test (also permits testing an unmodified upstream file)')
    parser.add_argument('--cxx', default=os.environ.get('CXX', 'c++'),
                        help='C++ compiler command; defaults to CXX or c++')
    args = parser.parse_args()
    source = args.source.read_text()
    actual = constructor(source)
    with tempfile.TemporaryDirectory(prefix='chainamps-allocator-test-') as tmp:
        tmp = Path(tmp)

        def execute(name, body):
            cpp, exe = tmp / (name + '.cpp'), tmp / name
            cpp.write_text(PREFIX + body + SUFFIX)
            subprocess.run(shlex.split(args.cxx) + ['-std=c++11', '-O0', str(cpp), '-o', str(exe)], check=True)
            return subprocess.run([str(exe)], text=True, capture_output=True)

        result = execute('production', actual)
        print(result.stdout, end='')
        if result.returncode:
            raise SystemExit(result.stderr or 'production allocation-width check failed')
        if re.search(r'\bcs_(malloc|calloc|realloc|free)\s*\(', source):
            raise SystemExit('generic CXSparse allocation/deallocation remains in sparse_interface.cpp')

        # Restore only the two old allocator spellings in the same constructor.
        # This is a negative control, not a second implementation of the code.
        if actual.count('cs_cl_malloc') != 2:
            raise RuntimeError('allocation call sites changed; review the negative control')
        old = execute('negative_control', actual.replace('cs_cl_malloc', 'cs_malloc'))
        if old.returncode == 0 or 'COUNT NARROWED: requested=4240446912' not in old.stderr:
            raise RuntimeError('negative control did not reproduce the original narrowing')
        print('PASS: negative control restores the original allocator calls and fails:')
        print(old.stderr, end='')
        print('Recording allocators only: no multi-gigabyte arrays or full-library integration exercised.')


if __name__ == '__main__':
    main()
