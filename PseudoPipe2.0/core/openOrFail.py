#!/usr/bin/env python3

import sys

def openOrFail(name, mode, msg='cannot open "%s".\n'):
    try:
        return open(name, mode)
    except (IOError, OSError) as e:
        try:
            sys.stderr.write(msg % name)
        except TypeError:
            sys.stderr.write(msg)
        sys.exit(1)

