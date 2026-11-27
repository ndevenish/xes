const fs = require('fs'), path = require('path');
const { transform } = require('sucrase');
const [, , dataFile, outDir, ...files] = process.argv;
const D = JSON.parse(fs.readFileSync(dataFile, 'utf8'));
const COLOURS = {
  'var(--cds-chart-categorical-1)': '#2563c9', 'var(--cds-chart-categorical-2)': '#d9711c',
  'var(--cds-chart-axis)': '#5b5b5b', 'var(--cds-chart-grid)': '#d4d4d4', 'var(--cds-chart-muted)': '#9a9a9a',
  'var(--cds-chart-reference)': '#c0392b', 'var(--cds-text-primary)': '#1c1c1c', 'var(--cds-text-secondary)': '#5f5f5f',
};
const KEEP = new Set(['viewBox', 'refX', 'refY', 'markerWidth', 'markerHeight']);
const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const flat = a => a.flat(Infinity).filter(c => c !== null && c !== undefined && c !== false);
function h(tag, props, ...kids) {
  props = props || {};
  if (typeof tag === 'function') return tag({ ...props, children: kids.length === 1 ? kids[0] : kids });
  let attrs = '';
  for (let [k, v] of Object.entries(props)) {
    if (k === 'key' || k === 'children' || v === '' || v === undefined) continue;
    if (COLOURS[v]) v = COLOURS[v];
    const name = KEEP.has(k) ? k : k.replace(/[A-Z]/g, m => '-' + m.toLowerCase());
    attrs += ` ${name}="${esc(v)}"`;
  }
  if (tag === 'svg') attrs += ' xmlns="http://www.w3.org/2000/svg" font-family="Helvetica, Arial, sans-serif"';
  let inner = flat(kids).map(c => (typeof c === 'object' && c.__svg ? c.s : esc(c))).join('');
  if (tag === 'svg') inner = '<rect width="100%" height="100%" fill="#ffffff"/>' + inner;
  return { __svg: true, s: `<${tag}${attrs}>${inner}</${tag}>` };
}
const claude = { Visualize: ({ sources, children }) => {
  const args = { datum: () => ({}) };
  for (const [k, v] of Object.entries(sources)) args[k] = v.data;
  return children(args);
} };
for (const f of files) {
  const code = transform(fs.readFileSync(f, 'utf8'), { transforms: ['jsx', 'imports'], jsxPragma: '__h', production: true }).code;
  const mod = { exports: {} };
  new Function('module', 'exports', '__h', 'claude', code)(mod, mod.exports, h, claude);
  const out = path.join(outDir, path.basename(f, '.jsx') + '.svg');
  fs.writeFileSync(out, '<?xml version="1.0" encoding="UTF-8"?>\n' + mod.exports.default(D).s + '\n');
  console.log('wrote', out);
}
