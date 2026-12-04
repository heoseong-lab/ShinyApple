# minimal reader for NetCDF classic (CDF-1/CDF-2) headers
import struct, numpy as np
TY = {1: ('b', 1), 2: ('c', 1), 3: ('>h', 2), 4: ('>i', 4), 5: ('>f', 4), 6: ('>d', 8)}
def parse(path):
    f = open(path, 'rb'); b = f.read(65536); f.close()
    assert b[:3] == b'CDF', b[:4]; ver = b[3]; p = [4]
    def u32():
        v = struct.unpack('>I', b[p[0]:p[0] + 4])[0]; p[0] += 4; return v
    def off():
        if ver == 1: return u32()
        v = struct.unpack('>Q', b[p[0]:p[0] + 8])[0]; p[0] += 8; return v
    def name():
        n = u32(); s = b[p[0]:p[0] + n].decode(); p[0] += (n + 3) // 4 * 4; return s
    def atts():
        tag = u32(); n = u32(); out = {}
        for _ in range(n):
            nm = name(); t = u32(); k = u32(); sz = TY[t][1] * k; raw = b[p[0]:p[0] + sz]; p[0] += (sz + 3) // 4 * 4
            out[nm] = raw.decode('utf-8', 'replace') if t == 2 else list(np.frombuffer(raw, dtype=TY[t][0]))
        return out
    numrecs = u32(); tag = u32(); nd = u32(); dims = [(name(), u32()) for _ in range(nd)]
    gatt = atts(); tag = u32(); nv = u32(); vars_ = []
    for _ in range(nv):
        nm = name(); k = u32(); dimids = [u32() for _ in range(k)]; a = atts(); t = u32(); vsize = u32(); begin = off()
        vars_.append(dict(name=nm, dims=[dims[i][0] for i in dimids], shape=[dims[i][1] for i in dimids], type=t, vsize=vsize, begin=begin, atts=a))
    return dict(version=ver, numrecs=numrecs, dims=dims, gatt=gatt, vars=vars_, header_end=p[0])
