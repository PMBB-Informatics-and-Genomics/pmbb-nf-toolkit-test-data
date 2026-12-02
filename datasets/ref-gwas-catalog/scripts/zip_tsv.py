"""Write <tsv> into <out.zip> as one deflated member named like the TSV, with fixed metadata.

usage: python3 -I zip_tsv.py <tsv> <out.zip>

Timestamp 1980-01-01 00:00:00, mode 0644, unix host, deflate level 9: the bytes depend only on
the input and the zlib version.
"""
import os
import sys
import zipfile


def main(tsv, out):
    info = zipfile.ZipInfo(os.path.basename(tsv), date_time=(1980, 1, 1, 0, 0, 0))
    info.compress_type = zipfile.ZIP_DEFLATED
    info.create_system = 3
    info.external_attr = 0o100644 << 16
    with open(tsv, "rb") as fh:
        data = fh.read()
    with zipfile.ZipFile(out, "w") as z:
        z.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
