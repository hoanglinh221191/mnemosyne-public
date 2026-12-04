"""Print a one-screen summary of MNEMOSYNE output files (.mnm).

    py -X utf8 tools/mnemo_read.py FILE.mnm [FILE.mnm ...] [--no-verify]

The reader is the package tools/mnemo_io (import mnemo_io); see its docstring and docs/io_formats.md.
"""
import argparse
import sys

import mnemo_io


def main(argv=None):
    parser = argparse.ArgumentParser(description="Summarize MNEMOSYNE .mnm files (docs/io_formats.md).")
    parser.add_argument("files", nargs="+")
    parser.add_argument("--no-verify", action="store_true", help="skip the payload CRC-32C checks")
    args = parser.parse_args(argv)
    status = 0
    for path in args.files:
        try:
            print(mnemo_io.summary(path, verify=not args.no_verify))
        except (OSError, mnemo_io.FormatError) as error:
            print(f"{path}: {error}", file=sys.stderr)
            status = 1
    return status


if __name__ == "__main__":
    sys.exit(main())
