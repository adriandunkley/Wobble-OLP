"""Package existing outputs and dependencies without repeating scientific analysis."""
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import zipfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--raw-harps', type=Path, required=True)
    ap.add_argument('--original-olp34', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--inputs-output', type=Path, help='Optional separate ZIP for the two source input archives')
    args = ap.parse_args()
    expected = {
        args.raw_harps: '9218ebd833f8971dcf304c7a6d9835de1c988dc5faae131f3eb939c7b9682586',
        args.original_olp34: '37c4a769a418a941350a5d4ce3e5b3969360e5da483c7f5d2642b89e90079f1f',
    }
    for path, digest in expected.items():
        if sha(path) != digest:
            raise ValueError(f'Input checksum mismatch: {path}')
    # Include the repository's historical dependencies and every current checkpoint
    # artifact, including the large arrays deliberately excluded from Git.
    tracked = subprocess.check_output(['git', 'ls-files', '-z'], cwd=REPO).decode().split('\0')
    paths = {REPO / p for p in tracked if p}
    paths.update(p for p in HERE.rglob('*') if p.is_file())
    paths = {p for p in paths if '__pycache__' not in p.parts and p.suffix not in {'.pyc', '.pyo'}}
    paths.discard(args.output.resolve())
    members = {f'Wobble-OLP/{p.relative_to(REPO).as_posix()}': p for p in paths}
    input_members = {'inputs/HARPS_RVBank_ver02.csv.zip': args.raw_harps,
                     'inputs/Wobble_OLP34_real_HARPS_research.zip': args.original_olp34}
    all_members = {**members, **input_members}
    manifest = {name: {'size_bytes': p.stat().st_size, 'sha256': sha(p)} for name, p in sorted(all_members.items())}
    if args.inputs_output is None:
        members.update(input_members)
    intro = '''Wobble-OLP 3.5 research package
Adrian Dunkley — research checkpoint, 6 December 2026 (Jamaica)

Start with Wobble-OLP/development/olp35/RESEARCH_REPORT.md or the PDF beside it.
REPRODUCE.md gives commands using a separate execution copy. The complete
original input archives are in inputs/. All large neural arrays, both failed
and corrected runs, and full numerical outputs are included.

Scientific status: REVISE. No new planet or validated discovery classifier is
claimed. The reserved stellar pool was not opened. Third-party source data
retain their attribution and terms; paper texts are linked, not repackaged.

PACKAGE_MANIFEST.json records SHA-256 hashes for every included source file.
The manifest and this note do not hash themselves. Separate archive digests
verify the delivered ZIP files.
'''
    if args.inputs_output:
        intro += ('\nDownload BOTH ' + args.output.name + ' and ' + args.inputs_output.name +
                  '. Extract both into the same new directory before following REPRODUCE.md.\n' +
                  'The separate source archive provides inputs/; this archive provides Wobble-OLP/.\n')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(args.output, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6, allowZip64=True) as z:
        z.writestr('START_HERE.txt', intro)
        z.writestr('PACKAGE_MANIFEST.json', json.dumps(manifest, indent=2) + '\n')
        for name, path in sorted(members.items()):
            method = zipfile.ZIP_STORED if path.suffix in {'.zip', '.npz', '.png', '.pdf'} else zipfile.ZIP_DEFLATED
            z.write(path, name, compress_type=method)
    with zipfile.ZipFile(args.output) as z:
        bad = z.testzip()
        if bad:
            raise ValueError(f'ZIP CRC failure: {bad}')
    result = {'path': str(args.output.resolve()), 'files': len(members) + 2,
              'size_bytes': args.output.stat().st_size, 'sha256': sha(args.output),
              'all_zip_crc_checks_passed': True}
    if args.inputs_output:
        args.inputs_output.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(args.inputs_output, 'w', compression=zipfile.ZIP_STORED, allowZip64=True) as z:
            z.writestr('SOURCE_INPUTS_README.txt', intro)
            z.writestr('INPUT_MANIFEST.json', json.dumps({n: manifest[n] for n in input_members}, indent=2) + '\n')
            for name, path in input_members.items():
                z.write(path, name)
        with zipfile.ZipFile(args.inputs_output) as z:
            if z.testzip():
                raise ValueError('Source input ZIP failed its CRC check')
        source = {'path': str(args.inputs_output.resolve()), 'files': len(input_members) + 2,
                  'size_bytes': args.inputs_output.stat().st_size, 'sha256': sha(args.inputs_output),
                  'all_zip_crc_checks_passed': True}
        args.inputs_output.with_suffix('.sha256').write_text(source['sha256'] + '  ' + args.inputs_output.name + '\n')
        result['source_inputs_archive'] = source
    args.output.with_suffix('.sha256').write_text(result['sha256'] + '  ' + args.output.name + '\n')
    args.output.with_suffix('.manifest.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
