export default (D) => {
  const al = 34 * Math.PI / 180, be = 9 * Math.PI / 180, ox = 110, oy = 250, R = 150, xc = 260, xd = 520, half = 90, f0 = 40, f1 = 140;
  const ka = 'var(--cds-chart-categorical-1)', edge = 'var(--cds-chart-axis)', grid = 'var(--cds-chart-grid)', ink = 'var(--cds-text-primary)', quiet = 'var(--cds-text-secondary)';
  const P = (x, y, z) => { const x1 = x * Math.cos(al) - z * Math.sin(al), z1 = x * Math.sin(al) + z * Math.cos(al); return [ox + x1, oy - (y * Math.cos(be) - z1 * Math.sin(be))]; };
  const C = (x, phi) => P(x, R * Math.sin(phi * Math.PI / 180), R * Math.cos(phi * Math.PI / 180));
  const poly = pts => pts.map((p, i) => `${i ? 'L' : 'M'}${p.at(0).toFixed(1)} ${p.at(1).toFixed(1)}`).join('');
  const arc = (x, a0, a1) => Array.from({length: 31}, (_, i) => C(x, a0 + (a1 - a0) * i / 30));
  const patch = [...arc(xc - half, f0, f1), ...arc(xc + half, f1, f0)];
  const s0 = P(0, 0, 0), d0 = P(xd, 0, 0), a0 = P(-60, 0, 0), a1 = P(680, 0, 0);
  const det = [P(xd - 45, 0, -60), P(xd + 45, 0, -60), P(xd + 45, 0, 60), P(xd - 45, 0, 60)];
  const rays = [50, 90, 130];
  const lbl = (p, dx, dy) => [p.at(0) + dx, p.at(1) + dy];
  const sa = lbl(C(xc - half, f1), 0, -42), sb = lbl(C(xc + half, f1), 0, -42);
  const cr = C(xc + half, 118);
  const rp = C(xc + half, 235), ax = P(xc + half, 0, 0);
  return <svg viewBox='0 0 760 470' role='img' aria-label='The crystal is a strip cut from a cylinder around the source-detector axis' fontSize='12'>
    <defs><marker id='cyl-arrow' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='6' markerHeight='6' orient='auto-start-reverse'><path d='M0 0L10 5L0 10z' fill={edge}/></marker><marker id='cyl-arrow-acc' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='6' markerHeight='6' orient='auto-start-reverse'><path d='M0 0L10 5L0 10z' fill={ka}/></marker></defs>
    <text x='24' y='28' fontSize='15' fontWeight='600' fill={ink}>The crystal is a strip cut from a cylinder around the source–detector axis</text>
    <text x='24' y='50' fontSize='11.5' fill={quiet}>Schematic 3D view, not to scale: straight along the axis (disperses energy), curved around it (focuses onto the axis)</text>
    <path d={poly(arc(xc - half, 0, 360)) + 'Z'} fill='none' stroke={grid} strokeDasharray='4 4'/>
    <path d={poly(arc(xc + half, 0, 360)) + 'Z'} fill='none' stroke={grid} strokeDasharray='4 4'/>
    <line x1={a0.at(0)} y1={a0.at(1)} x2={a1.at(0)} y2={a1.at(1)} stroke={edge} strokeDasharray='6 4'/>
    <text x={a1.at(0)} y={a1.at(1) + 18} textAnchor='end' fontSize='11.5' fill={quiet}>cylinder axis</text>
    <path d={poly(det) + 'Z'} fill={ka} fillOpacity='0.15' stroke={ka} strokeWidth='1.25'/>
    <path d={poly(patch) + 'Z'} fill={ka} fillOpacity='0.25' stroke={ka} strokeWidth='1.5'/>
    <g fill='none' stroke={ka} strokeWidth='1.1'>{rays.map(phi => <g><path d={poly([s0, C(xc, phi)])}/><path d={poly([C(xc, phi), d0])} markerEnd='url(#cyl-arrow-acc)'/></g>)}</g>
    <line x1={ax.at(0)} y1={ax.at(1)} x2={rp.at(0)} y2={rp.at(1)} stroke={edge} markerEnd='url(#cyl-arrow)'/>
    <text x={(ax.at(0) + rp.at(0)) / 2 - 4} y={(ax.at(1) + rp.at(1)) / 2 + 16} fontSize='12' fill={ink}>R</text>
    <circle cx={s0.at(0)} cy={s0.at(1)} r='5' fill={ink}/>
    <text x={s0.at(0)} y={s0.at(1) + 22} textAnchor='middle' fill={ink}>source</text>
    <text x={d0.at(0) + 10} y={d0.at(1) + 46} textAnchor='middle' fill={ink}>detector</text>
    <line x1={sa.at(0)} y1={sa.at(1)} x2={sb.at(0)} y2={sb.at(1)} stroke={edge} markerEnd='url(#cyl-arrow)' markerStart='url(#cyl-arrow)'/>
    <text x={(sa.at(0) + sb.at(0)) / 2} y={(sa.at(1) + sb.at(1)) / 2 - 14} textAnchor='middle' fontSize='11.5' fill={ink}>straight along the axis: energy disperses along x</text>
    <line x1={cr.at(0) + 4} y1={cr.at(1) - 4} x2='596' y2='176' stroke={edge} strokeWidth='0.8'/><text x='600' y='166' fontSize='11.5' fill={ink}><tspan x='600' dy='0'>curved around the axis</tspan><tspan x='600' dy='15'>(radius R): rays leaving</tspan><tspan x='600' dy='15'>the source at different</tspan><tspan x='600' dy='15'>angles refocus onto it</tspan></text>
  </svg>;
};
