"""Small ifort/MKL regression cases. Run with python tools/test_lspaini.py bin/heom_quick2 [old_binary]."""
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile

import numpy as np


def read_state(path, sparse):
    """Reconstruct all RDM/ADO entries in the occupation basis."""
    with path.open('rb') as f:
        def record():
            size, = struct.unpack('<i', f.read(4))
            buf = f.read(size)
            assert struct.unpack('<i', f.read(4))[0] == size
            return buf

        if not sparse:
            norb, spin, _, _, _ = struct.unpack('<5i', record())
            count, = struct.unpack('<q', record())
            n = (2 * spin)**norb
            return np.array([np.frombuffer(record(), '<c16').reshape(n, n, order='F')
                             for _ in range(count)])
        norb, spin, _, tier, _, count = struct.unpack('<5iq', f.read(28))
        assert tier < 0
        n = (2 * spin)**norb
        f.read(16*n*n)
        nblock, length = struct.unpack('<2q', f.read(16))
        assert nblock == count
        indices = []
        for _ in range(count):
            nnz, = struct.unpack('<i', f.read(4))
            rows, cols = np.fromfile(f, '<i4', 2*nnz).reshape(2, nnz) - 1
            assert np.all(np.diff(rows + cols*n) > 0)
            indices.append((rows, cols))
        assert sum(len(r) for r, c in indices) == length
        a = np.zeros((count, n, n), complex)
        for block, (r, c) in zip(a, indices):
            block[r, c] = np.fromfile(f, '<c16', len(r))
        return a


def run(exe, folder, mode, rho, steps, init=4, resume=0, field='T', source='file'):
    folder.mkdir(exist_ok=True)
    job = {'dense': 'lsparse=F', 'old': 'lsparse=T', 'off': 'lsparse=T lspaini=F',
           'new': 'lsparse=T lspaini=T'}[mode]
    lines = [str(init), '3', '2', '1', '2', '1', '5.0', '0.1', '0.1', '0.0 0.0',
             str((steps - 0.5)*0.002), '0.002', '',
             ' $para1 eup=-0.4 edown=-0.7 uu=1.3 fixdot=' + field + ' $end',
             ' $field fieldtype=0 $end', ' 1.d-20 1.d-20',
             ' $jobinfo ' + job + ' $end',
             ' $guess0 grandom=F' + ('' if mode == 'new' else ' lbzman=F') + ' $end',
             ' $resume lresume=T nresume=1 icont=' + str(resume) + ' $end']
    if rho is not None and len(rho) == 16:
        lines[3] = '2'
        lines[7] = '0.1 0.15'
        lines[13] = (' $para4 e1up=-0.5 e1down=-0.4 e2up=-0.8 e2down=-0.3 uu1=1.1 uu2=1.0 '
                     'u12=0.2 t12=0.12 j12=0.05 fixdot=T $end')
    if rho is not None:
        values = rho.flatten(order='F')
        if source == 'file':
            lines.append(' $readini lreadini=T lreadfile=T $end')
            text = str(rho.size) + '\n' + ''.join('(%s,%s)\n' % (z.real, z.imag) for z in values)
            (folder / 'rhoini.data').write_text(text)
        elif source == 'matrix':
            lines += [' $readini lreadini=T lreadmat=T $end',
                      ' '.join(map(str, values.real)), ' '.join(map(str, values.imag))]
        else:
            lines += [' $readini lreadini=T $end', ' '.join(map(str, rho.diagonal().real))]
    with (folder / 'input').open('w') as out:
        print(*lines, sep='\n', file=out)
    with (folder / 'input').open('rb') as inp, (folder / 'log').open('wb') as log:
        status = subprocess.run([exe], cwd=folder, stdin=inp, stdout=log, stderr=log,
                                timeout=90, env=dict(os.environ, OMP_NUM_THREADS='1',
                                                     MKL_NUM_THREADS='1', OMP_STACKSIZE='64M'))
    text = (folder / 'log').read_text(errors='replace')
    if status.returncode or 'Job finished on' not in text:
        raise RuntimeError(str(folder) + '\n' + text[-1600:])
    if mode in ('new', 'dense'):
        name = 'rho_spa' if mode == 'new' else 'variables'
        state = read_state(folder / (name + ('.sav' if init == 2 else '_td.sav')), mode == 'new')
        assert np.isfinite(state).all()
        return state


def check(root, exe, old):
    rho = np.diag([0.1, 0.4, 0.4, 0.1]).astype(complex)
    if old:
        for mode, binary in [('old', old), ('off', exe)]:
            run(binary, root / mode, mode, rho, 4)
        for name in ['curr.data', 'popu.data', 'engy.data', 'rhotime.data']:
            assert (root / 'old' / name).read_bytes() == (root / 'off' / name).read_bytes(), name
        print('legacy outputs identical')
    for i, (ab, value, steps, field, source) in enumerate([
            ((1, 2), 0, 4, 'T', 'diag'), ((1, 2), 0.1, 1, 'T', 'file'),
            ((1, 2), 0.1+0.2j, 12, 'T', 'file'), ((0, 3), 0.05j, 4, 'T', 'matrix'),
            ((1, 2), 0.2j, 5, 'F', 'file')]):
        r = rho.copy()
        r[ab] = value
        r[ab[::-1]] = np.conj(value)
        dense = run(exe, root / ('d%d' % i), 'dense', r, steps, field=field)
        folder = root / ('s%d' % i)
        if old and i == 2:
            shutil.copytree(root / 'off', folder)
        sparse = run(exe, folder, 'new', r, steps, field=field, source=source)
        print(i, 'blocks', len(dense), 'max error', abs(sparse-dense).max())
        np.testing.assert_allclose(sparse, dense, rtol=1e-10, atol=1e-12)
        if i == 2:
            shutil.copyfile(folder / 'TAPE_1004.resume', folder / 'TAPE.resume')
            resumed = run(exe, folder, 'new', None, steps, resume=1)
            np.testing.assert_allclose(resumed, dense, rtol=1e-10, atol=1e-12)
            print('snapshot restart passed')
    for i, ab in enumerate([(5, 10), (6, 9)]):
        two = np.eye(16, dtype=complex) / 16
        two[ab] = 0.02 + 0.03j
        two[ab[::-1]] = np.conj(two[ab])
        dense = run(exe, root / 'd_two', 'dense', two, 6)
        sparse = run(exe, root / 's_two', 'new', two, 6)
        print('two-orbital', i, 'blocks', len(dense), 'max error', abs(sparse-dense).max())
        np.testing.assert_allclose(sparse, dense, rtol=1e-10, atol=1e-12)
    stable = root / 'steady'
    run(exe, stable, 'new', r, 2, init=2)
    run(exe, stable, 'new', None, 2, init=1)
    print('steady to time propagation passed')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory(prefix='heom-test-', dir='.') as directory:
        check(Path(directory), Path(sys.argv[1]).resolve(),
              Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None)
