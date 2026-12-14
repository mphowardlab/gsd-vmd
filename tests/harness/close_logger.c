// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

// Counts close() calls on descriptors that are not open, which is how a second close of the same
// file shows up. Preload this library (DYLD_INSERT_LIBRARIES on macOS, LD_PRELOAD on Linux) and ask
// for the count with close_logger_bad_closes().

#if !defined(__APPLE__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE // for RTLD_NEXT
#endif

#include <dlfcn.h>
#include <errno.h>
#include <unistd.h>

static int bad_closes = 0;

//! Number of close() calls so far that failed because the descriptor was not open
int close_logger_bad_closes(void)
    {
    return bad_closes;
    }

static void count(int fd, int retval, int error)
    {
    if (fd >= 0 && retval == -1 && error == EBADF)
        ++bad_closes;
    }

#if defined(__APPLE__)

// dyld replaces calls to close() in every other image with logged_close; calls made from this
// library itself still reach the real close()
static int logged_close(int fd)
    {
    int retval = close(fd);
    int error = errno;
    count(fd, retval, error);
    errno = error;
    return retval;
    }

__attribute__((used)) static const struct
    {
    const void* replacement;
    const void* replacee;
    } interposers[] __attribute__((section("__DATA,__interpose")))
    = {{(const void*)logged_close, (const void*)close}};

#else

// the preloaded definition comes first in symbol lookup, and forwards to the next one
int close(int fd)
    {
    static int (*real_close)(int) = NULL;
    if (!real_close)
        real_close = (int (*)(int))dlsym(RTLD_NEXT, "close");
    int retval = real_close(fd);
    int error = errno;
    count(fd, retval, error);
    errno = error;
    return retval;
    }

#endif
