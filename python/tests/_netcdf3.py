"""A NetCDF classic writer for test input, so that no package is needed."""

import struct


def _name(text):
    raw = text.encode()
    return struct.pack(">i", len(raw)) + raw + b"\0" * (-len(raw) % 4)


def write(path, dims, variables):
    """`dims`: name -> length. `variables`: name -> (dimension names slowest
    first, flat values, dict of text attributes). Everything is double."""
    index = {name: i for i, name in enumerate(dims)}
    dim_list = struct.pack(">ii", 0x0A, len(dims)) + b"".join(
        _name(n) + struct.pack(">i", size) for n, size in dims.items())

    def header(begins):
        out = b"CDF\x01" + struct.pack(">i", 0) + dim_list
        out += struct.pack(">ii", 0, 0)
        out += struct.pack(">ii", 0x0B, len(variables))
        for (name, (names, values, atts)), begin in zip(
                variables.items(), begins):
            out += _name(name) + struct.pack(">i", len(names))
            out += b"".join(struct.pack(">i", index[d]) for d in names)
            out += struct.pack(">ii", 0x0C if atts else 0, len(atts))
            for key, text in atts.items():
                out += _name(key) + struct.pack(">i", 2) + _name(text)
            out += struct.pack(">iii", 6, 8 * len(values), begin)
        return out

    at = len(header([0] * len(variables)))
    begins = []
    for _, values, _ in variables.values():
        begins.append(at)
        at += 8 * len(values)
    with open(path, "wb") as f:
        f.write(header(begins))
        for _, values, _ in variables.values():
            f.write(struct.pack(f">{len(values)}d", *values))
