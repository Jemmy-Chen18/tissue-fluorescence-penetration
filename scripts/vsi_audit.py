"""Read cellSens 3.2 standalone two-IFD VSI mosaics. No external ETS support.
Imported by sections.py. Verify the channel and acquisition fields before comparing.
"""
import hashlib
import re
import struct

import numpy as np
import tifffile

# Selected numerical tag keys follow Bio-Formats 8.5 CellSensReader.
# The contents of the second IFD and subsequent IS metadata blocks are local.
def private_tags(data):
    """Yield header offset, key, scalar/vector. Numbers inside grouped tags
    have a separate 'VALUE' field (0x10000002) preceded by a unit string.
    """
    for head in re.finditer(b'\x18\x00IS\x92\x01\x00\x00',data):
        pos=head.start()
        if pos+24>len(data):
            continue
        step,_,count,_=struct.unpack_from('<4I',data,pos+8)
        if count>2048 or step!=24:
            continue
        for _ in range(count):
            loc=pos+step
            if loc+16>len(data):
                break
            tag,key,nxt,length=struct.unpack_from('<4I',data,loc)
            if tag&0x80000000: # nested list, read its header separately
                yield loc + 16, key, None
            elif tag&0x40000000:
                yield pos, key, length
            elif length<=4096 and loc+16+length<=len(data):
                raw=data[loc+16:loc+16+length]
                if tag in (0x2000,0xd):
                    yield pos,key,raw.decode('utf-16le','replace')
                elif tag in (0xa,0x104,0x10c,0x7,0x8,0x100,0x103,0x2003):
                    fmt='d' if tag in (0xa,0x104,0x10c) else 'q' if tag in (7,8) else 'i'
                    size=struct.calcsize('<'+fmt)
                    if length and length%size==0:
                        vals=struct.unpack('<'+fmt*(length//size),raw)
                        yield pos,key,vals[0] if len(vals)==1 else vals
            if not nxt or nxt<=step:
                break
            step=nxt

def read_one(file):
    with tifffile.TiffFile(file) as f:
        if len(f.pages)!=2:
            raise ValueError(f'{file.name}: this audit expects two IFDs only')
        page=f.pages[1]
        if page.ndim!=2 or page.dtype!=np.uint16 or page.compression!=1:
            raise ValueError(f'{file.name}: expected uncompressed unsigned 16-bit 2D IFD1')
        img=page.asarray()
        sis=page.tags[33560].value
        stamp=page.tags[306].value
        with file.open('rb') as stream:
            stream.seek(page.offset)
            data=stream.read()
    rows=list(private_tags(data))
    def first(key):
        return next(v for pos,k,v in rows if k==key and v is not None)
    def quantity(key,unit):
        # Find first requested nested quantity with an adjacent IS header.
        for i,(pos,k,v) in enumerate(rows[:-1]):
            if k==key and v is None:
                if not any(p==pos and k2==0x10000000 and v2==unit for p,k2,v2 in rows[i+1:]):
                    continue
                return next(v2 for p2,k2,v2 in rows[i+1:] if p2==pos and k2==0x10000002)
        raise ValueError(f'{file.name}: missing nested measurement {key}')
    laser={}
    for i,(pos,k,v) in enumerate(rows):
        if k==122000:
            laser_name=next(value for _,key,value in reversed(rows[:i]) if key==120116)
            if 'OBIS' not in laser_name: continue
            unit=next(value for _,key,value in rows[i+1:] if key==0x10000000)
            if unit!='10^0%^1': raise ValueError(f'Unexpected illumination unit {unit}')
            laser[v]=next(value for _,key,value in rows[i+1:] if key==0x10000002)
    xy=first(2018)
    scale=first(2019)
    if (not np.allclose(scale,1e6*np.array([sis['pixelsizex'],sis['pixelsizey']]),rtol=1e-9)
        or not np.allclose(scale,first(20007),rtol=1e-9)
        or not np.allclose(xy,first(20006),rtol=1e-9)
        or first(2020)!='10^-6m^1' or first(2011)!='10^-6m^1'
        or first(2419)!=sis['name'] or first(120060)!=sis['magnification']):
        raise ValueError(f'{file.name}: inconsistent metadata')
    bits=first(100049)
    if not 1<=bits<=16: raise ValueError('Invalid bit depth')
    try:
        z=quantity(2014,'10^-6m^1')
    except ValueError:
        z=''
    return dict(file=file.name,internal_document=first(11),software=first(34),version=first(35),
        datetime_IFD1=stamp,width_px=img.shape[1],height_px=img.shape[0],channel=first(2419),
        camera=first(120116),objective=first(120063),magnification=first(120060),NA=first(120061),
        X_um_px=scale[0],Y_um_px=scale[1],origin_X_um=xy[0],origin_Y_um=xy[1],Z_um=z,
        exposure_us=first(100002),gain=first(100003),binning_X=first(100015),binning_Y=first(100016),
        gamma_display=first(2005),display_low=first(2003)[0],display_high=first(2003)[1],
        **{f'OBIS_{k}_setting_pct':laser[k] for k in sorted(laser)},
        storage_dtype=img.dtype.name,detector_bits=bits,max_DN=img.max(),
        at_or_above_ceiling_px=np.count_nonzero(img>=(2**bits-1)),zeros_px=np.count_nonzero(img==0),
        sha256_IFD1_le=hashlib.sha256(img.astype('<u2',copy=False)).hexdigest())
