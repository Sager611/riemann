import pathlib
d = pathlib.Path(__file__).parent
(d / 'IdTest.lean').write_text((d / 'header.txt').read_text() + (d / 'check_defs.txt').read_text() + (d / 'id_test.txt').read_text())
print('ok')
