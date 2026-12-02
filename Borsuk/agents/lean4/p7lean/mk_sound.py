import pathlib, sys
d = pathlib.Path(__file__).parent
parts = sys.argv[1:]
(d / 'SoundTest.lean').write_text((d / 'header.txt').read_text() + (d / 'check_defs.txt').read_text() + ''.join((d / p).read_text() for p in parts))
print('ok')
