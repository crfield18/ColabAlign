'''Numba compilation shared by the compiled kernels (tree building, profile alignment).'''

from numba import njit as _numba_njit


def njit(function):
    '''Compile with Numba, caching the machine code on disk when possible.

    Numba refuses to cache when neither the package folder nor the user cache
    folder is writable (e.g. a read-only container); compile per process then.'''
    try:
        return _numba_njit(cache=True, nogil=True)(function)
    except RuntimeError:
        return _numba_njit(nogil=True)(function)
