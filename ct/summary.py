"""One page from whatever is finished.  python3 summary.py RESULTS (standard library only)"""
import sys, os, json, glob
R = sys.argv[1]; J = lambda f: json.load(open(f'{R}/{f}')) if os.path.exists(f'{R}/{f}') else {}
f3 = lambda v: '-' if v is None else ('%.3g' % v if isinstance(v, (int, float)) else ', '.join('%.3g' % a if isinstance(a, (int, float)) else str(a) for a in v) if isinstance(v, list) else str(v))
print('# Tests C, D, E: state of the results\n\nNumbers only. Verdicts follow RULES_CDE.md.\n\n## Steps\n')
for l in open(R + '/STATUS.txt').read().splitlines()[-40:] if os.path.exists(R + '/STATUS.txt') else []: print('-', l)
c = J('C_summary.json') or {}; s = J('C_slab.json')
print('\n## C: what the reconstruction throws away\n')
if s: print('- rebuild against the published volume:', s.get('verdict'), {k: v for k, v in s.get('against_published', {}).items()}, '| shift', s.get('registration', {}).get('shift'), '| mean of the two halves against all:', f3(s.get('halves_mean_against_all')), '| filter made afterwards against rebuilt:', s.get('filter_afterwards_against_rebuilt'))
if c.get('noise'):
    n = c['noise']; print('- halves agree down to (um, correlation 0.5 and 0.143):', n['halves_agree_down_to_um'], '->', n['verdict'], '\n\n| detail | noise share | at most (finer scan) | signal now | with 2x angles | with 4x | quarter/half noise (2 = pure counting noise) |\n| :-- | --: | --: | --: | --: | --: | --: |')
    for k, v in n['bands'].items(): print('|', k, '|', ' | '.join(f3(v.get(a)) for a in ('noise_share', 'noise_share_at_most', 'signal_share_now', 'signal_share_double', 'signal_share_fourfold', 'quarter_noise_over_half_noise')), '|')
    print('\n- noise share over all detail under 150 um, by filter:', {k: round(v, 4) for k, v in c['filters'].items()}, '; check with a real rebuild at delta_beta 100:', c.get('filters_check')); print('- other heights:', c.get('other_heights'))
if c.get('ink'):
    i = c['ink']; print('\n- ink profile:', i['parts'], 'parts,', i['blocks'], 'blocks; published effect alive:', i['published_effect_alive'], '; strongest t:', {k: round(v, 2) for k, v in i['max_t'].items()}); print('- error with half the angles over all angles:', f3(i['error_half_over_all']), '; t ratio:', f3(i['all_over_half']), '->', i['verdict_noise']); print('- share of noise in the error:', f3(i['noise_share_of_error']), '; perfect denoising gains at most a factor', f3(i['perfect_denoising_gains_at_most'])); print('- noise share between bare pixels after averaging n x n pixels:', {k: round(v, 4) for k, v in i['noise_after_averaging'].items()}); print('- best other filter:', i['best_filter'], '->', i['verdict_filter'])
d = J('DE_summary.json')
if d:
    print('\n## D: ink off the written face\n\n- blocks', d['blocks'], 'skipped', d['skipped'])
    if d.get('D'): [print('-', k, f3(v)) for k, v in d['D'].items()]
    print('\n## E: second witness on the next sheet\n')
    if d.get('E'):
        e = d['E']; c = e['copy']; print('- verdict:', e['verdict'], '| blocks', e['blocks'], '| old share (not deciding)', f3(e['second_bump_share_frozen']), '| old numbers of the first run came out again:', d.get('same_as_first_run'), '\n- tests:', c['tests'], '\n- dent:', e['dent'], '\n\n| share of the own ink | value | error | p along | p height | left when moved along | in height |\n| :-- | --: | --: | --: | --: | --: | --: |')
        for k, v in c['shares'].items(): print('|', k, '|', ' | '.join(f3(v[a]) for a in ('share', 'error', 'p_along', 'p_height', 'when_moved_along', 'when_moved_in_height')), '|')
        print('\n| gap from (um) | at the next back | in free air, same distance | as far behind | ink rays |\n| :-- | --: | --: | --: | --: |'); [print('|', k, '|', ' | '.join(f3(v[a]) for a in ('next', 'air', 'behind', 'rays')), '|') for k, v in c['by_gap_um'].items()]
        print('\n- shift maps:'); [print('  -', k, {a: (b if isinstance(b, list) else round(b, 4)) for a, b in v.items()}) for k, v in e['maps'].items() if v]
        print('\n| number | ink minus bare | error | cells | p any | p along | p height |\n| :-- | --: | --: | --: | --: | --: | --: |'); [print(f"| {k} | {f3(v['ink_minus_bare'])} | {f3(v['error'])} | {v['cells']} | {f3(v['p'])} | {f3(v['p_along'])} | {f3(v['p_height'])} |") for k, v in e['table'].items() if '_' not in k or k.split('_')[-1] in ('own', 'next', 'behind')]
