#!/usr/bin/env python3
"""Checks that an update signature was made with the update key that BlueMolecule carries.

    python3 tools/update_key_id.py FILE.sig desktop/updater-key.pub

Both files are minisign files as Tauri writes them (base64 of the minisign text, or the text itself). Their key IDs
(8 bytes after the 2-byte algorithm, shown as in "minisign public key: …") must be the same: installed copies verify
each update with the public key they were built with, so an update signed with another key can never be installed.
Prints both IDs; exits 1, with a GitHub Actions error line, when they differ.
"""
import base64
import binascii
import sys


def minisign_text(path):
    raw = open(path, 'rb').read().strip()
    try:
        text = base64.b64decode(raw).decode('utf-8')
        if text.startswith('untrusted comment:'):
            return text
    except (binascii.Error, UnicodeDecodeError):
        pass
    return raw.decode('utf-8')


def key_id(path):
    lines = [ln for ln in minisign_text(path).splitlines() if ln.strip()]
    if len(lines) < 2 or not lines[0].startswith('untrusted comment:'):
        raise SystemExit('::error::%s is not a minisign key or signature file.' % path)
    blob = base64.b64decode(lines[1])
    return blob[2:10][::-1].hex().upper()


def main(argv):
    if len(argv) != 3:
        raise SystemExit(__doc__)
    signed, carried = key_id(argv[1]), key_id(argv[2])
    print('the signing key is %s; desktop/updater-key.pub is %s' % (signed, carried))
    if signed != carried:
        print('::error::The secret TAURI_SIGNING_PRIVATE_KEY is the key %s, but desktop/updater-key.pub is the key %s: '
              'installed copies could never install updates signed with it. Put the matching public key in '
              'desktop/updater-key.pub, or the matching private key and its password in the two secrets.' % (signed, carried))
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
