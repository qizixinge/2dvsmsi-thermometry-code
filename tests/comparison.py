"""Export the frozen controls and check both manuscript macro sets."""
from pathlib import Path
import re
import os

root = Path(__file__).resolve().parents[1]
results = Path(os.getenv('VSMSI_OUTPUT_DIR') or root/'output')/'results'
pattern = re.compile(r'^\\newcommand\{\\n([A-Za-z]+)\}\{([^{}]+)\}\s*$', re.M)


def macros(files):
    table = {}
    for path in files:
        text = path.read_text(encoding='utf8')
        entries = pattern.findall(text)
        if not entries or len(entries) != text.count(r'\newcommand'):
            raise ValueError(f'Check malformed macro definitions in {path}')
        for name, value in entries:
            if name in table or re.search('nan|inf|placeholder', value, re.I):
                raise ValueError(f'Check duplicate or invalid {name} in {path}')
            table[name] = value
    return table


def export():
    history = results/'uncorrected'
    frozen = [history/name for name in ('numbers.tex', 'numbers_gre_residual.tex',
              'numbers_gre_sensitivity.tex', 'numbers_roi_position.tex', 'numbers_snr.tex',
              'numbers_paired_tests.tex')]
    controls = macros(frozen)
    current = macros([results/p.name for p in frozen])
    if len(controls) != 868 or controls.keys() != current.keys():
        raise ValueError('Restore all historical inputs and regenerate all six current macro files.')
    different = sum(current[k] != val for k, val in controls.items())
    if different < 250:
        raise ValueError('Columns too similar. Check VSMSI_VARIANT and the analysis inputs.')
    baseline = macros([root/'results'/'numbers_binshift.tex'])
    common = {k for k in current if 'Bs'+k in baseline}
    if len(baseline) != 401 or len(common) != 373:
        raise ValueError('Restore the archived bin-shift baseline and check the macro inventory.')
    for k in sorted(common):
        if current[k] != baseline['Bs'+k]:
            # The probe-II-end window counts differ because the gel streak was retraced on Fig. 1 on 2026-12-27.
            if not k.startswith(('Prec', 'Snr')) and not re.match(r'Rpos\w+Rule[AB]Two', k):
                raise ValueError(f'Investigate the unexpected regression in {k}.')
            print('Check auxiliary input change:', k)
    if any(current[k] != controls[k] for k in controls if k.startswith(('GreRes','GreSens'))):
        raise ValueError('Check GRE inputs and acquisition order.')
    renamed = {'Unc'+k: val for k, val in controls.items()}
    target = results/'numbers_uncorrected.tex'
    target.write_text(''.join(r'\newcommand{\n%s}{%s}' % pair + '\n'
                              for pair in renamed.items()), encoding='utf8', newline='\n')
    if macros([target]) != renamed:
        raise ValueError('Check output permissions and regenerate the historical macros.')
    # Baseline macros without a counterpart in the main analysis: displacement constants, the midpoint direction
    # check and the largest per-ROI differences between the two analyses.
    meta = {k: val for k, val in baseline.items() if k[2:] not in current}
    if len(meta) != 28 or not all(k.startswith('Bs') for k in meta):
        raise ValueError('Check the archived bin-shift baseline: expected 28 macros without a main-analysis counterpart.')
    meta_file = results/'numbers_binshift_meta.tex'
    meta_file.write_text(''.join(r'\newcommand{\n%s}{%s}' % pair + '\n' for pair in meta.items()),
                         encoding='utf8', newline='\n')
    if macros([meta_file]) != meta:
        raise ValueError('Check output permissions and regenerate numbers_binshift_meta.tex.')
    print(f'PASS: {len(controls)} controls, {different} different, {len(common)} baseline matches checked, {len(meta)} baseline-only macros exported')


if __name__ == '__main__':
    export()
