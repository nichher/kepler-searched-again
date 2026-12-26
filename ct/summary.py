"""One page from whatever is finished.  python3 summary.py RESULTS (standard library only)"""
import sys, os, json, glob
R = sys.argv[1]; J = lambda f: json.load(open(f'{R}/{f}')) if os.path.exists(f'{R}/{f}') else {}
f3 = lambda v: '-' if v is None else ('%.3g' % v if isinstance(v, (int, float)) else ', '.join('%.3g' % a if isinstance(a, (int, float)) else str(a) for a in v) if isinstance(v, list) else str(v))
print('# Third run: proof of the faster loop, test C\n\nNumbers only. Verdicts follow RULES_CDE.md.\n\n## Steps\n')
for l in open(R + '/STATUS.txt').read().splitlines()[-40:] if os.path.exists(R + '/STATUS.txt') else []: print('-', l)
p = J('PROOF.json')
if p:
    print('\n## The faster CPU loop on a real scan\n\n-', p.get('verdict', 'not finished'), '|', p['cores'], 'cores | times faster:', p.get('times_faster'), '\n- seconds, slab run:', p.get('slab_s'), '; all but the backprojection:', p.get('all_but_backprojection_s'), '; backprojection:', p.get('backprojection_s'), '; three whole slices:', p.get('whole_slices_s')); [print('-', k, v['slices'], 'slices', 'same bits' if v['same'] else 'DIFFERENT') for k, v in p.get('same_bits', {}).items()]
v = J('C_variants.json')
if v:
    print('\n## Which setting rebuilds the published volume\n\n| setting | match, median | over 40 um | agreement at 25-40 um | power there against published | offset |\n| :-- | --: | --: | --: | --: | :-- |')
    for k, a in v.items(): print('|', k, '|', ' | '.join([f3(a['match_q10_q50'][1]), f3(a['over_40um']), f3(a['bands']['40-25um']['agreement']), f3(a['bands']['40-25um']['power_ratio']), str(a['offset'])]) if 'bands' in a else 'failed: ' + a.get('failed', '')[-120:].replace('|', '/'), '|')
    print('\nchosen:', J('C_setting.json').get('name'))
g = J('C_measured_geometry.json')
if g: print('\n- noise share with the measured geometry (small box):', {k: round(b['noise_share'], 4) for k, b in g['bands'].items()})
c = J('C_summary.json') or {}; s = J('C_slab.json')
print('\n## C: what the reconstruction throws away\n')
if s: print('- rebuild against the published volume:', s.get('verdict'), {k: v for k, v in s.get('against_published', {}).items()}, '| shift', s.get('registration', {}).get('shift'), '| mean of the two halves against all:', f3(s.get('halves_mean_against_all')), '| filter made afterwards against rebuilt:', s.get('filter_afterwards_against_rebuilt'))
if c.get('noise'):
    n = c['noise']; print('- halves agree down to (um, correlation 0.5 and 0.143):', n['halves_agree_down_to_um'], '->', n['verdict'], '\n\n| detail | noise share | at most (finer scan) | signal now | with 2x angles | with 4x | quarter/half noise (2 = pure counting noise) |\n| :-- | --: | --: | --: | --: | --: | --: |')
    for k, v in n['bands'].items(): print('|', k, '|', ' | '.join(f3(v.get(a)) for a in ('noise_share', 'noise_share_at_most', 'signal_share_now', 'signal_share_double', 'signal_share_fourfold', 'quarter_noise_over_half_noise')), '|')
    print('\n- noise share over all detail under 150 um, by filter:', {k: round(v, 4) for k, v in c['filters'].items()}, '; check with a real rebuild at delta_beta 100:', c.get('filters_check')); print('- other heights:', c.get('other_heights'))
if c.get('ink'):
    i = c['ink']; print('\n- ink profile:', i['parts'], 'parts,', i['blocks'], 'blocks; published effect alive:', i['published_effect_alive'], '; strongest t:', {k: round(v, 2) for k, v in i['max_t'].items()}); print('- error with half the angles over all angles:', f3(i['error_half_over_all']), '; t ratio:', f3(i['all_over_half']), '->', i['verdict_noise']); print('- share of noise in the error:', f3(i['noise_share_of_error']), '; perfect denoising gains at most a factor', f3(i['perfect_denoising_gains_at_most'])); print('- noise share between bare pixels after averaging n x n pixels:', {k: round(v, 4) for k, v in i['noise_after_averaging'].items()}); print('- best other filter:', i['best_filter'], '->', i['verdict_filter'])
