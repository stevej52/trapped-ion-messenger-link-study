"""Small Windows OpenCL 1.2 driver for 1-D kernels with buffer and uint args.

buffer() copies its input. Each Job owns all its buffers until close().
run() flushes without waiting. read() waits for earlier commands in that job.
Run this file directly for a two-context smoke test on all visible GPUs.
"""
import ctypes as c
import operator
from typing import NamedTuple
import numpy as np

import os
_cl = c.WinDLL(os.environ.get("MOTION_OPENCL_DRIVER","OpenCL"))
V, I, U, B, S = c.c_void_p, c.c_int32, c.c_uint32, c.c_uint64, c.c_size_t
ref = c.byref


def _bind(name, result, *args):
    f = getattr(_cl, "cl" + name)
    f.restype, f.argtypes = result, args
    return f


_platforms = _bind("GetPlatformIDs", I, U, V, V)
_devices = _bind("GetDeviceIDs", I, V, B, U, V, V)
_info = _bind("GetDeviceInfo", I, V, U, S, V, V)
_context = _bind("CreateContext", V, V, U, V, V, V, V)
_queue = _bind("CreateCommandQueue", V, V, V, B, V)
_program = _bind("CreateProgramWithSource", V, V, U, V, V, V)
_build = _bind("BuildProgram", I, V, U, V, c.c_char_p, V, V)
_log = _bind("GetProgramBuildInfo", I, V, V, U, S, V, V)
_kernel = _bind("CreateKernel", V, V, c.c_char_p, V)
_kinfo = _bind("GetKernelInfo", I, V, U, S, V, V)
_buffer = _bind("CreateBuffer", V, V, B, S, V, V)
_arg = _bind("SetKernelArg", I, V, U, S, V)
_enqueue = _bind("EnqueueNDRangeKernel", I, V, V, U, V, V, V, U, V, V)
_read = _bind("EnqueueReadBuffer", I, V, V, U, S, S, V, U, V, V)
_flush = _bind("Flush", I, V)
_finish = _bind("Finish", I, V)
_release = {kind: _bind("Release"+kind, I, V)
            for kind in ("MemObject", "Kernel", "Program", "CommandQueue", "Context")}


def _check(err, where):
    if err:
        raise RuntimeError(f"{where} failed with OpenCL error {err}")


def _string(f, *params):
    n = S()
    _check(f(*params, 0, None, ref(n)), f.__name__)
    b = c.create_string_buffer(n.value)
    _check(f(*params, n.value, b, None), f.__name__)
    return b.value.decode("utf8", "replace").strip()


class Device(NamedTuple):
    name: str
    handle: int
    platform: int


def devices():
    n = U()
    _check(_platforms(0, None, ref(n)), "GetPlatformIDs")
    platforms = (V*n.value)()
    _check(_platforms(n, platforms, None), "GetPlatformIDs")
    out = []
    for p in platforms:
        err = _devices(p, 4, 0, None, ref(n))  # CL_DEVICE_TYPE_GPU
        if err == -1:  # CL_DEVICE_NOT_FOUND
            continue
        _check(err, "GetDeviceIDs")
        ids = (V*n.value)()
        _check(_devices(p, 4, n, ids, None), "GetDeviceIDs")
        out.extend(Device(_string(_info, d, 0x102B), d, p) for d in ids)
    return out


class _Buffer(NamedTuple):
    handle: int
    size: int
    owner: object


class Job:
    def __init__(self, device, source, kernel_name):
        self.device = device
        self._owned = []
        self._owner = object()
        d = V(device.handle)
        props = (V*3)(0x1084, device.platform, None)  # CL_CONTEXT_PLATFORM
        src = c.c_char_p(source.encode("utf8"))
        try:
            self.ctx = self._new("Context", _context, props, 1, ref(d), None, None)
            self.q = self._new("CommandQueue", _queue, self.ctx, d, 0)
            prog = self._new("Program", _program, self.ctx, 1, ref(src), None)
            err = _build(prog, 1, ref(d), b"-cl-std=CL1.2", None, None)
            if err:
                msg = _string(_log, prog, d, 0x1183)
                raise RuntimeError(f"{device.name} OpenCL build error {err}\n{msg}")
            self.k = self._new("Kernel", _kernel, prog, kernel_name.encode("ascii"))
            n = U()
            _check(_kinfo(self.k, 0x1191, c.sizeof(n), ref(n), None), "GetKernelInfo")
            self.nargs = n.value
        except BaseException:
            self.close()
            raise

    def _new(self, kind, f, *args):
        err = I()
        handle = f(*args, ref(err))
        _check(err.value, f.__name__)
        self._owned.append((kind, handle))
        return handle

    def _open(self):
        if not self._owned:
            raise RuntimeError("Job is closed")

    def _handle(self, buf):
        if not isinstance(buf, _Buffer) or buf.owner is not self._owner:
            raise ValueError("Buffer must belong to this Job")
        return buf.handle

    def buffer(self, array):
        self._open()
        a = np.ascontiguousarray(array)
        if not a.nbytes or a.dtype.hasobject:
            raise ValueError("Expected a nonempty array with no Python objects")
        h = self._new("MemObject", _buffer, self.ctx, 1 | 32, a.nbytes, a.ctypes.data)
        return _Buffer(h, a.nbytes, self._owner)

    def run(self, global_n, *args):
        self._open()
        n = operator.index(global_n)
        if not 0 < n <= S(-1).value or len(args) != self.nargs:
            raise ValueError(f"Expected positive work size and {self.nargs} arguments")
        for i, a in enumerate(args):
            if isinstance(a, _Buffer):
                arg = V(self._handle(a))
            else:
                value = operator.index(a)
                if not 0 <= value <= 0xffffffff:
                    raise OverflowError(f"Argument {i} is outside uint32")
                arg = U(value)
            _check(_arg(self.k, i, c.sizeof(arg), ref(arg)), f"SetKernelArg {i}")
        _check(_enqueue(self.q, self.k, 1, None, ref(S(n)), None, 0, None, None),
               "EnqueueNDRangeKernel")
        _check(_flush(self.q), "Flush")

    def finish(self):
        self._open()
        _check(_finish(self.q), "Finish")

    def read(self, buffer, np_array):
        self._open()
        h = self._handle(buffer)
        a = np_array
        if (not isinstance(a, np.ndarray) or not a.flags.writeable or a.dtype.hasobject
                or not 0 < a.nbytes <= buffer.size):
            raise ValueError("Expected a writable nonempty array fitting the buffer")
        dest = a if a.flags.c_contiguous else np.empty(a.shape, dtype=a.dtype)
        _check(_read(self.q, h, 1, 0, dest.nbytes, dest.ctypes.data, 0, None, None),
               "EnqueueReadBuffer")
        if dest is not a:
            a[...] = dest
        return a

    def release_buffer(self,buf):
        handle = self._handle(buf)
        self._owned.remove(("MemObject",handle))
        _check(_release["MemObject"](handle),"free buffer")

    def close(self):
        try:
            if self._owned and hasattr(self, "q"):
                self.finish()
        finally:
            while self._owned:
                kind, handle = self._owned.pop()
                _release[kind](handle)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


if __name__ == "__main__":
    from contextlib import ExitStack
    code = """__kernel void add(__global uint *a, __global uint *b, uint k) {
        size_t i=get_global_id(0); b[i]=a[i]+k;
    }"""
    a = np.arange(257, dtype=np.uint32)
    with ExitStack() as stack:
        jobs = []
        for d in devices():
            j = stack.enter_context(Job(d, code, "add"))
            jobs.append((j, j.buffer(a), j.buffer(np.zeros_like(a))))
        if not jobs:
            raise RuntimeError("No GPU found")
        for j, x, y in jobs:
            j.run(len(a), x, y, 17)
        for j, x, y in jobs:
            j.finish()
            out = np.empty_like(a)
            j.read(y, out)
            np.testing.assert_array_equal(out, a+17)
            print(j.device.name, "passed", out.size, "uint32 additions")


