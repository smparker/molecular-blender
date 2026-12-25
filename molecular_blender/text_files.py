# Copyright (C) 2014-2026 Shane Parker, Joshua Szekely
# SPDX-License-Identifier: GPL-3.0-or-later

"""Open text files whose encoding is unknown."""
import codecs


def _as_latin1(error):
    if not isinstance(error, UnicodeDecodeError):
        raise error
    return error.object[error.start:error.end].decode('latin-1'), error.end


codecs.register_error('molecular_blender.latin1', _as_latin1)


def open_text(path):
    """Read UTF-8 on every platform, with or without a byte-order mark.

    Other bytes are read as Latin-1. They mostly come from an Å or an accent in a
    comment, which must not prevent an import.
    """
    return open(path, encoding='utf-8-sig', errors='molecular_blender.latin1')
