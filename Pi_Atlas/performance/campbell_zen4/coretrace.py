"""Record solver CPU time that Windows attributes to threads pinned to one physical core."""
import ctypes as C
from ctypes import wintypes as W
import struct

import psutil

win = C.WinDLL("kernel32", use_last_error=True)
win.GetLogicalProcessorInformationEx.argtypes = [C.c_int, C.c_void_p, C.POINTER(W.DWORD)]
win.OpenThread.argtypes = [W.DWORD, W.BOOL, W.DWORD]
win.OpenThread.restype = W.HANDLE
win.CloseHandle.argtypes = [W.HANDLE]


class GroupAffinity(C.Structure):
    _fields_ = [("mask", C.c_size_t), ("group", W.WORD), ("reserved", W.WORD*3)]


win.GetThreadGroupAffinity.argtypes = [W.HANDLE, C.POINTER(GroupAffinity)]
win.SetThreadAffinityMask.argtypes = [W.HANDLE, C.c_size_t]
win.SetThreadAffinityMask.restype = C.c_size_t


def physical_masks():
    size = W.DWORD()
    win.GetLogicalProcessorInformationEx(0, None, C.byref(size))
    buf = C.create_string_buffer(size.value)
    if not win.GetLogicalProcessorInformationEx(0, buf, C.byref(size)):
        raise C.WinError(C.get_last_error())
    masks = []
    pos = 0
    while pos < size.value:
        rel, length = struct.unpack_from("<II", buf, pos)
        groups, = struct.unpack_from("<H", buf, pos+30)
        if rel != 0 or groups != 1 or length < 48:
            raise ValueError("Expected one Windows CPU group on this machine")
        mask, group = struct.unpack_from("<QH", buf, pos+32)
        if group != 0:
            raise ValueError("Unexpected CPU group")
        masks.append(mask)
        pos += length
    return sorted(masks)


class CoreTrace:
    def __init__(self, pid, smt=False):
        self.process = psutil.Process(pid)
        self.masks = physical_masks()
        self.handles = {}
        self.previous = {}
        self.ticks = [0.0]*len(self.masks)
        self.samples = 0
        self.assigned = {}
        self.original = {}
        self.audit_complete = False
        self.smt = smt

    def sample(self):
        try:
            threads = self.process.threads()
        except psutil.NoSuchProcess:
            return
        self.samples += 1
        live = {t.id for t in threads}
        occupied = [self.assigned[tid] for tid in self.assigned if tid in live]
        for tid, user, system in threads:
            if tid not in self.handles:
                self.handles[tid] = win.OpenThread(0x0060, False, tid)
            affinity = GroupAffinity()
            handle = self.handles[tid]
            if not handle or not win.GetThreadGroupAffinity(handle, C.byref(affinity)):
                continue
            mask = affinity.mask
            total = user+system
            old_mask, old_time = self.previous.get(tid, (0, total))
            if mask and mask == old_mask and total > old_time and affinity.group == 0:
                for i, core in enumerate(self.masks):
                    if (core & mask) == mask:
                        self.ticks[i] += total-old_time
                        break
            # Assign only active solver threads. Never change the parent or any
            # other process. Balance distinct physical cores before SMT siblings.
            if not self.audit_complete and tid not in self.assigned and total > old_time and mask:
                eligible = [(i,c & mask) for i,c in enumerate(self.masks) if c & mask]
                if eligible:
                    i, available = min(eligible, key=lambda e: (sum(bool(m & self.masks[e[0]])
                                              for m in occupied), self.ticks[e[0]], e[0]))
                    lanes = [1 << k for k in range(available.bit_length()) if available & (1 << k)]
                    lane = min(lanes,key=occupied.count) if self.smt else lanes[0]
                    original = win.SetThreadAffinityMask(handle,lane)
                    if original:
                        self.original[tid] = original
                        self.assigned[tid] = lane
                        occupied.append(lane)
                        mask = lane
            self.previous[tid] = mask,total
        # After positive CPU accounting on every core, return placement to the
        # engine. Its FFT scheduling performs better with the full eligible set.
        if not self.audit_complete and min(self.ticks) >= .0625:
            for tid,mask in self.original.items():
                if tid in live:
                    win.SetThreadAffinityMask(self.handles[tid],mask)
            self.audit_complete = True

    def close(self):
        for handle in self.handles.values():
            if handle:
                win.CloseHandle(handle)
        return dict(samples=self.samples, core_masks=[hex(m) for m in self.masks],
                    pinned_thread_cpu_seconds_per_core=self.ticks,
                    cores_with_measured_cpu=sum(v > 0 for v in self.ticks),
                    affinity_audit_completed=self.audit_complete)
