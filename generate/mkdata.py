import tomllib, json, math, sys
cfg = tomllib.load(open(sys.argv[1], 'rb'))
HC = 12398.42; P = cfg['detector']['pixel_size_mm']
def width(c):
    l, chip = c % 256, c // 256
    return 2 if (l == 255 and chip < 3) or (l == 0 and chip > 0) else 1
starts = []; a = 0
for c in range(1024): starts.append(a); a += width(c)
def phys_to_col(p):
    c = max(i for i, s in enumerate(starts) if s <= p)
    return c + (p - starts[c]) / width(c)
def x_of_e(cal, e):
    th0 = math.asin(HC / cal['e_ref_ev'] / (2 * cal['d_spacing_a']))
    th = math.asin(HC / e / (2 * cal['d_spacing_a']))
    return cal['x_ref'] + cal['sign'] * (1/math.tan(th) - 1/math.tan(th0)) * 2 * cal['radius_mm'] / P
refs = {'Ka': [('ka2', 'Kα2', 6390.84), ('ka1', 'Kα1', 6403.84)], 'Kb': [('kb13', 'Kβ1,3', 7057.98), ('kb25', 'Kβ2,5', 7108.1)]}
rois, marks, cal = [], [], []
n = {'Ka': 0, 'Kb': 0}
cnt = {k: sum(1 for r in cfg['roi'] if r['emission'] == k and r['enabled'] and 'calibration' in r) for k in n}
for r in cfg['roi']:
    k = r['emission']
    status = 'disabled' if not r['enabled'] else ('used' if r.get('merge', True) else 'not merged')
    rois.append(dict(name=r['name'], kind=k, y0=r['y'][0], y1=r['y'][1], x0=r['x'][0], x1=r['x'][1], status=status,
                     side='left' if k == 'Ka' or not r['enabled'] else 'right'))
    c = r.get('calibration')
    if not (r['enabled'] and c): continue
    for key, lab, e in refs[k][:2] if k == 'Ka' else refs[k][:1]:
        marks.append(dict(roi=r['name'], line=lab, col=round(phys_to_col(x_of_e(c, e)), 1), y0=r['y'][0], y1=r['y'][1]))
    shade = 1 - 0.65 * n[k] / max(cnt[k] - 1, 1); n[k] += 1
    cal.append(dict(roi=r['name'], line=k, d=c['d_spacing_a'], R=c['radius_mm'], eref=c['e_ref_ev'], xref=c['x_ref'], shade=round(shade, 2), refl=c['reflection']))
ka = [c for c in cal if c['line'] == 'Ka']
R = sum(c['R'] for c in ka) / len(ka)
th = math.asin(HC / ka[0]['eref'] / (2 * ka[0]['d']))
setup = dict(theta=f"{math.degrees(th):.2f}", R=f"{R:.0f}", L=f"{R/math.sin(th):.0f}", axial=f"{2*R/math.tan(th):.0f}")
refl = {k: next(c['refl'] for c in cal if c['line'] == k) for k in ('Ka', 'Kb')}
json.dump(dict(rois=rois, marks=marks, cal=cal, refs=[dict(key=a, label=b, line=k, e=e) for k, v in refs.items() for a, b, e in v],
               setup=setup, refl=refl), sys.stdout, indent=1, ensure_ascii=False)
