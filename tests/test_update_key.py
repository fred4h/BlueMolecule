#!/usr/bin/env python3
"""tools/update_key_id.py: the release workflow's check that the signing key is the one BlueMolecule carries
(desktop/updater-key.pub). Synthetic minisign files with made-up key IDs; no real key is used."""
import base64
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(ROOT, 'tools', 'update_key_id.py')
passed = failed = 0


def check(cond, msg):
    global passed, failed
    if cond:
        passed += 1
    else:
        failed += 1
        print('  FAIL:', msg)


def minisign(kind, key_id_hex, payload_len, wrap=True):
    """A file shaped like Tauri's: base64 of the minisign text (or the text itself when wrap is False)."""
    blob = b'Ed' + bytes.fromhex(key_id_hex)[::-1] + bytes(payload_len)
    text = 'untrusted comment: %s\n%s\n' % (kind, base64.b64encode(blob).decode())
    if kind.startswith('signature'):
        text += 'trusted comment: timestamp:0\tfile:probe\n' + base64.b64encode(bytes(64)).decode() + '\n'
    return base64.b64encode(text.encode()) if wrap else text.encode()


def run(sig, pub):
    with tempfile.TemporaryDirectory() as d:
        ps, pp = os.path.join(d, 'probe.sig'), os.path.join(d, 'updater-key.pub')
        open(ps, 'wb').write(sig)
        open(pp, 'wb').write(pub)
        r = subprocess.run([sys.executable, TOOL, ps, pp], capture_output=True, text=True)
        return r.returncode, r.stdout + r.stderr


A, B = '48E0FD7D8C1E163D', '32CC10D2EB151263'
code, out = run(minisign('signature from tauri secret key', A, 64), minisign('minisign public key: ' + A, A, 32))
check(code == 0 and ('is %s; desktop/updater-key.pub is %s' % (A, A)) in out, 'the same key passes: ' + out)
code, out = run(minisign('signature from tauri secret key', B, 64), minisign('minisign public key: ' + A, A, 32))
check(code == 1 and '::error::' in out and B in out and A in out, 'another key stops the release and names both keys: ' + out)
code, out = run(minisign('signature from tauri secret key', A, 64, wrap=False), minisign('minisign public key: ' + A, A, 32, wrap=False))
check(code == 0, 'plain minisign text is read too: ' + out)
code, out = run(b'not a key', minisign('minisign public key: ' + A, A, 32))
check(code != 0 and 'not a minisign' in out, 'a damaged file is refused: ' + out)
# the key in git is a public key, never a secret one
pub = open(os.path.join(ROOT, 'desktop', 'updater-key.pub'), 'rb').read()
check(base64.b64decode(pub.strip()).decode().startswith('untrusted comment: minisign public key:'), 'desktop/updater-key.pub is a public key')

print('Update key tests: %d passed, %d failed' % (passed, failed))
sys.exit(1 if failed else 0)
