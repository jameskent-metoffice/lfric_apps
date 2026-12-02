#!/usr/bin/env python3
"""
Change the river exchanges of an OASIS3-MCT namcouple for CaMa-Flood in place of
the JULES river model.

* The runoff that LFRic sends (surf_roff, sub_surf_roff) is remapped onto the
  CaMa-Flood grid (camaT, NX x NY) instead of the river grid (rivT), with weights
  of the same name apart from the grid.
* The inland basin flow of the JULES river model (inland_outflow) is not
  provided by CaMa-Flood: its exchange is removed if the namcouple has it.
* The river outflow to the ocean (outflow_per_river) is kept, with its grid
  set to the number of rivers that CaMa-Flood sends (those of NEMO).
* The number of fields ($NFIELDS) is updated.

Usage: cama_namcouple.py NAMCOUPLE NX NY NRIVERS
"""
import re
import sys

STATUS = ('EXPORTED', 'EXPOUT', 'AUXILARY', 'IGNOUT', 'IGNORED', 'INPUT',
          'OUTPUT')
RECEIVED = ('surf_roff', 'sub_surf_roff')
REMOVED = ('inland_outflow',)
SENT = 'outflow_per_river'


def reindent(old_line, text):
    """The text with the indentation of the line it replaces."""
    return old_line[:len(old_line) - len(old_line.lstrip())] + text + '\n'


def is_header(line):
    """A field starts with its names, and ends with the status of the field."""
    words = line.split()
    return len(words) >= 7 and words[-1] in STATUS


def field_extent(lines, header):
    """The end of the lines of the field: after the last of its lines that is
    not a comment, before the next field or the end of the section."""
    end = header + 1
    for n in range(header + 1, len(lines)):
        if is_header(lines[n]) or lines[n].lstrip().startswith('$'):
            break
        if lines[n].strip() and not lines[n].lstrip().startswith('#'):
            end = n + 1
    return end


def find_field(lines, name):
    """The line of the field that is sent or received with the given name."""
    found = [n for n, line in enumerate(lines)
             if is_header(line) and name in line.split()[:2]]
    if len(found) != 1:
        raise ValueError('Expected one field %s in the namcouple, found %i' %
                         (name, len(found)))
    return found[0]


def change_namcouple(lines, nx, ny, nrivers):
    """Returns the lines of the new namcouple."""
    out = list(lines)

    # The river outflow has one point per river, as many as CaMa-Flood sends
    header = find_field(out, SENT)
    sent = out[header + 1].split()
    sent[0] = sent[2] = str(nrivers)
    out[header + 1] = reindent(out[header + 1], ' '.join(sent))

    # The runoff goes to the CaMa-Flood grid
    for name in RECEIVED:
        header = find_field(out, name)
        grid = out[header + 1].split()
        if grid[4:6] != ['lfricT', 'rivT']:
            raise ValueError('The grids of %s are %s, not lfricT rivT' %
                             (name, ' '.join(grid[4:6])))
        grid[2:4] = [str(nx), str(ny)]
        grid[5] = 'camaT'
        out[header + 1] = reindent(out[header + 1], ' '.join(grid))
        for n in range(header + 2, field_extent(out, header)):
            out[n] = out[n].replace('_to_rivT_', '_to_camaT_')

    # The inland basin flow, if sent, is removed with the comments that
    # introduce it
    for name in REMOVED:
        if not any(is_header(line) and name in line.split()[:2] for line in out):
            continue
        header = find_field(out, name)
        start = header
        while out[start - 1].lstrip().startswith('#'):
            start -= 1
        out[start:field_extent(out, header)] = []

    # The number of fields
    nfields = sum(1 for line in out if is_header(line))
    for n, line in enumerate(out):
        if re.match(r'\s*\$NFIELDS', line):
            out[n + 1] = reindent(out[n + 1], str(nfields))
            break
    else:
        raise ValueError('$NFIELDS is not in the namcouple')
    return out


def main(argv):
    """Entry point."""
    if len(argv) != 5:
        sys.exit(__doc__)
    path = argv[1]
    nx, ny, nrivers = (int(value) for value in argv[2:5])
    with open(path, 'r') as namcouple:
        lines = namcouple.readlines()
    try:
        lines = change_namcouple(lines, nx, ny, nrivers)
    except ValueError as err:
        sys.exit('[FAIL] %s: %s' % (path, err))
    with open(path, 'w') as namcouple:
        namcouple.writelines(lines)


if __name__ == '__main__':
    main(sys.argv)
