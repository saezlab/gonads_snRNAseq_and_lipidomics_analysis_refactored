import zipfile, zlib, struct, io, sys, runpy
CK = 32 << 20
class Seekable(io.RawIOBase):
    def __init__(s, path, member):
        z = zipfile.ZipFile(path); info = z.getinfo(member)
        s.f = open(path, 'rb'); s.f.seek(info.header_offset)
        h = s.f.read(30); assert h[:4] == b'PK\x03\x04'
        n, e = struct.unpack('<HH', h[26:30])
        s.data0 = info.header_offset + 30 + n + e
        s.size = info.file_size; s.pos = 0
        s.ck = []  # (uncompressed_offset, compressed_offset, decompobj copy, leftover)
        s._reset()
    def _reset(s):
        s.d = zlib.decompressobj(-15); s.uoff = 0; s.coff = s.data0; s.buf = b''
        if not s.ck: s.ck.append((0, s.data0, s.d.copy(), b''))
    def _restore(s, target):
        best = max((c for c in s.ck if c[0] <= target), key=lambda c: c[0])
        s.uoff, s.coff, d, s.buf = best[0], best[1], best[2].copy(), best[3]; s.d = d
    def _advance(s, target):
        # decompress forward until uoff+len(buf) > target
        while s.uoff + len(s.buf) <= target and s.uoff + len(s.buf) < s.size:
            # drop buf
            s.uoff += len(s.buf); s.buf = b''
            s.f.seek(s.coff); chunk = s.f.read(1 << 20); s.coff += len(chunk)
            out = s.d.decompress(chunk)
            # checkpoint at chunk boundary
            if s.uoff // CK != (s.uoff + len(out)) // CK:
                s.ck.append((s.uoff + len(out), s.coff, s.d.copy(), b''))
            s.buf = out
    def readinto(s, b):
        want = len(b)
        if s.pos >= s.size: return 0
        if not (s.uoff <= s.pos < s.uoff + len(s.buf)):
            if s.pos < s.uoff: s._restore(s.pos)
            else:
                cands = [c for c in s.ck if c[0] <= s.pos and c[0] > s.uoff + len(s.buf)]
                if cands: s._restore(s.pos)
            s._advance(s.pos)
        i = s.pos - s.uoff; data = s.buf[i:i + want]
        b[:len(data)] = data; s.pos += len(data); return len(data)
    def seek(s, off, wh=0):
        s.pos = off if wh == 0 else (s.pos + off if wh == 1 else s.size + off); return s.pos
    def tell(s): return s.pos
    def readable(s): return True
    def seekable(s): return True
