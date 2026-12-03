"""Small, dependency-free readers for Percolator TSV output."""
import csv


def read_leading_columns(path, columns):
    """Read named values from fixed leading Percolator columns.

    Percolator appends a variable number of protein columns.  Reading by header
    names can make pandas infer an earlier field as the index when those rows
    contain extra tab-separated proteins, so the stable leading layout is used.
    """
    with open(path, newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows, None)
        if header is None:
            return []
        positions = {name: header.index(name) for name in columns}
        values = []
        for row in rows:
            if any(index >= len(row) for index in positions.values()):
                continue
            values.append(tuple(row[index] for index in positions.values()))
        return values
