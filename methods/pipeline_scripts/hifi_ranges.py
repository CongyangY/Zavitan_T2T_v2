"""Select the seekable prefix of the Zavitan HiFi FASTQ before the Revio stream."""
from concurrent.futures import ThreadPoolExecutor
import os, sys, zlib

fd = os.open(sys.argv[1], os.O_RDONLY)
# The remaining Revio members are reblocked by hifi_tail.sh from this offset.
size = 132596245090
assert os.pread(fd, 3, size) == bytes.fromhex('1f8b08')
def next_member(start):
    pos = start
    while pos < min(start+(128<<20),size):
        block = os.pread(fd, 8*1024**2+2, pos)
        i = -1
        while True:
            i = block.find(b'\x1f\x8b\x08', i+1)
            if i < 0:
                break
            try:
                data = zlib.decompressobj(31).decompress(os.pread(fd, 65536, pos+i), 512)
            except zlib.error:
                continue
            if pos+i < size and data.startswith(b'@') and b'/ccs' in data.split()[0]:
                return pos+i
        pos += 8*1024**2
    return size

with ThreadPoolExecutor(4) as pool:
    offsets = sorted(set(pool.map(next_member, range(0,size,2_000_000_000))) | {size})
assert offsets[0] == 0 and offsets[-1] == size
for i,(lo,hi) in enumerate(zip(offsets,offsets[1:])):
    print(f'{i:03}',lo,hi-lo,sep='\t')
