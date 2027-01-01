import assert from 'node:assert/strict';
import { openSync, closeSync, readdirSync, readFileSync, unlinkSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { inflateSync } from 'node:zlib';
import { execFileSync, spawnSync } from 'node:child_process';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const read = path => readFileSync(path, 'latin1');
const title = 'Lower Bounds for Supersingular Primes with Prescribed Quadratic Splitting';
const version = '6.0.0';
const date = 'January 1, 2027';
const author = 'omoriray';
const isoDate = '2027-01-01';
const python = process.platform === 'win32' ? 'python' : 'python3';

function checkTree(dir) {
  for (const entry of readdirSync(dir, { withFileTypes: true })) {
    if (dir === '.' && entry.name === '.git') continue;
    const path = join(dir, entry.name);
    assert.match(entry.name, /^[\x20-\x7e]+$/, path);
    if (entry.isDirectory()) checkTree(path);
    else {
      assert(entry.isFile(), 'Unexpected filesystem entry ' + path);
      assert.doesNotMatch(read(path), /[^\t\n\r\x20-\x7e]/,
        path + ' contains non-ASCII or control bytes. After Tectonic run node scripts/ascii-pdf.mjs');
    }
  }
}

// Compare the page drawing commands, ignoring timestamps and compression.
function pages(pdf, byline, pdfTitle = title) {
  assert.doesNotMatch(pdf, /[^\t\n\r\x20-\x7e]/);
  assert(pdf.startsWith('%PDF-1.5\n%ASCII\n') && pdf.endsWith('%%EOF\n'));
  const streams = [...pdf.matchAll(/\nstream\n([\da-f\n]+)>\nendstream/g)]
    .map(m => inflateSync(Buffer.from(m[1].replaceAll('\n', ''), 'hex')).toString('latin1'));
  const hex = value => Buffer.from('\ufeff' + value, 'utf16le').swap16().toString('hex');
  assert(streams.some(s => s.includes('/Title<' + hex(pdfTitle) + '>/Author<' + hex(byline) + '>')),
    'PDF title or author mismatch');
  const content = streams.filter(s => s.includes(' BT '));
  assert(content.length, 'Missing PDF pages');
  return content;
}

function checkPaper(path) {
  const src = read(path);
  assert.doesNotMatch(src, /check\s*\.\s*mjs|\.github|\bscripts[\\/]|\.(?:py|mjs)\b|\b[a-z]:[\\/][\w.-]+[\\/]|workshop[\\/]/i, 'Infrastructure in ' + path);
  assert.doesNotMatch(src, /\\tag\b/);
  assert(src.includes('\\numberwithin{equation}{section}') && src.includes('hypertexnames=false'));
  const tex = src.replaceAll('\r\n', '\n').replace(/(?<!\\)%.*/g, '');
  const matches = pattern => Array.from(tex.matchAll(pattern), m => m[1]);
  const labels = matches(/\\label\{([^}]+)\}/g);
  const refs = matches(/\\(?:ref|eqref|pageref|autoref|nameref)\*?\{([^}]+)\}/g);
  const keys = matches(/\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}/g);
  const cites = matches(/\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g)
    .flatMap(group => group.split(',').map(key => key.trim()));
  assert(labels.length && keys.length, path);
  assert.equal(new Set(labels).size, labels.length, 'Duplicate label in ' + path);
  assert.equal(new Set(keys).size, keys.length, 'Duplicate bibliography key in ' + path);
  assert.deepEqual(refs.filter(k => !labels.includes(k)), [], 'Undefined references in ' + path);
  assert.deepEqual(cites.filter(k => !keys.includes(k)), [], 'Missing citations in ' + path);
  assert.deepEqual(keys.filter(k => !cites.includes(k)), [], 'Uncited entries in ' + path);
  assert.equal(matches(/\\begin\{(theorem)\}/g).length, 6);
  assert.deepEqual(matches(/\\begin\{theorem\}\\label\{([A-Z])\}/g), ['A', 'B', 'C', 'D', 'E', 'F']);
  for (const single of ['\\begin{document}', '\\begin{abstract}', '\\maketitle',
      '\\begin{thebibliography}', '\\end{document}']) {
    assert.equal(tex.split(single).length, 2, single + ' in ' + path);
  }
  const [uniform] = matches(/\\section\{[^}]+\}\\label\{uniform\}([\s\S]*?)\\appendix/g);
  assert(uniform, 'Missing section for Theorem F in ' + path);
  assert.equal(uniform.split('\\subsection{').length - 1, 5);
  assert.match(uniform, /\\begin\{theorem\}\\label\{F\}\s+Under \(Z\)/);
  assert.match(uniform, /\\begin\{corollary\}\\label\{uniformtest\}/);
  assert(uniform.includes('\\cite[p.~3, Theorem~1.1 and Corollary~1.2]{CT}'));
  assert(tex.includes('\\href{https://hexagonmath.org/pdf/2610.00200v2}{Hexagon 2610.00200v2}'));
  assert.doesNotMatch(tex, /References prefixed by M|M, (?:Lemma|Theorem|\\S)|\blines \d+--\d+|\\texttt\{paper\//);
  assert.match(tex, /\\begin\{proposition\}\\label\{heightcap\}/);
  assert.match(tex, /\\begin\{equation\}\\label\{newseq\}/);
  assert.deepEqual(matches(/pdftitle=\{([^}]*)\}/g), [title]);
  const titles = matches(/\\title(?:\[[^\]]*\])?\{([^}]*)\}/g);
  assert.deepEqual(titles.map(t => t.replace('$p$', 'p').replaceAll('\n', ' ')), [title]);
  assert.deepEqual(matches(/\\date\{([^}]*)\}/g), [date + ' (v' + version + ')']);
  assert.deepEqual(matches(/pdfauthor=\{([^}]*)\}/g), [author]);
  assert.deepEqual(matches(/\\author\{([^}]*)\}/g), [author]);
  checkPdf(path, title);

  const heading = '\\subsection{Methodology and AI Assistance Disclosure}';
  assert.equal(src.split(heading).length, 2);
  assert.deepEqual(src.match(/^% (?:BEGIN|END)_DISCLOSURE$/gm),
    ['% BEGIN_DISCLOSURE', '% END_DISCLOSURE']);
  const block = /% BEGIN_DISCLOSURE\r?\n([\s\S]+?)\r?\n% END_DISCLOSURE/.exec(src);
  assert(block && block[1].includes('OpenAI') && block[1].includes('Codex'));
  assert.doesNotMatch(block[1], /\\(?:begin|end|section|subsection|bibitem|label)\b/);
  const sections = [...src.matchAll(/^\\subsection\*?\{.*\}$/gm)];
  assert.equal(sections[0][0], heading);
  assert.equal(sections[1][0], '\\subsection{The counting function}');
  assert.equal(src.slice(sections[0].index, sections[1].index).replaceAll('\r\n', '\n'),
    heading + '\n' + block[0].replaceAll('\r\n', '\n') + '\n\n');
  assert(block[1].includes(author + ' directed the project and is solely responsible'));
  console.log(path + ' has ' + labels.length + ' labels and ' + keys.length + ' bibitems');
  return src;
}

function checkPdf(path, pdfTitle) {
  const pdf = path.replace(/\.tex$/, '.pdf');
  const rebuilt = pages(read(pdf), author, pdfTitle);
  const count = Number(/Output written on .+?\((\d+) pages?[,)]/.exec(read(path.replace(/\.tex$/, '.log')))[1]);
  assert.equal(rebuilt.length, count);
  console.log(pdf + ': ' + count + ' pages, errors=0 warnings=0 overfull=0 underfull=0 undefined=0');
  if (process.argv.includes('--compare-head')) {
    // File descriptors also work on Windows runners that forbid child pipes.
    const snapshot = pdf + '.' + process.pid + '.head.log';
    const fd = openSync(snapshot, 'wx');
    try {
      execFileSync('git', ['cat-file', 'blob', 'HEAD:' + pdf], { stdio: ['ignore', fd, 'inherit'] });
      assert.deepEqual(rebuilt, pages(read(snapshot), author, pdfTitle), 'Stale pages in ' + pdf);
    } finally {
      closeSync(fd);
      unlinkSync(snapshot);
    }
  }
}

const env = { ...process.env };
if (process.platform === 'win32') env.FONTCONFIG_FILE = join(process.cwd(), '.github/fonts.conf');
const editions = ['main', 'tlms-submission'];
for (const edition of editions) {
  const base = 'paper/' + edition;
  const buildLog = base + '.build.log';
  const fd = openSync(buildLog, 'w');
  const cached = process.argv.includes('--only-cached') ? ['--only-cached'] : [];
  const run = spawnSync('tectonic', ['-X', 'compile', ...cached, '--keep-logs', base + '.tex'],
    { env, stdio: ['ignore', fd, fd] });
  closeSync(fd);
  if (run.error) throw run.error;
  const output = read(buildLog);
  assert.equal(run.status, 0, output);
  const log = read(base + '.log');
  const diagnostics = (output + '\n' + log).split(/\r?\n/).filter(line =>
    /warning:|error:|^!|overfull|underfull|undefined (references|citations)|missing character|fontconfig error/i.test(line));
  assert.equal(diagnostics.length, 0, diagnostics.join('\n'));
  assert.match(log, /Disclosure page 2\b/);
}
execFileSync(process.execPath, ['scripts/ascii-pdf.mjs'], { stdio: 'inherit' });
assert.deepEqual(readdirSync('paper').filter(name => /\.(tex|pdf)$/.test(name)).sort(),
  editions.flatMap(name => [name + '.pdf', name + '.tex']));
checkTree('.');
const main = checkPaper('paper/main.tex');
const journal = checkPaper('paper/tlms-submission.tex');
assert.deepEqual(pages(read('paper/main.pdf'), author),
  pages(read('paper/tlms-submission.pdf'), author), 'PDF page content differs');
assert.equal(journal, main, 'Manuscripts differ');
const metadata = JSON.parse(read('.zenodo.json'));
assert.equal(metadata.title, title);
assert.equal(metadata.version, version);
assert.equal(metadata.publication_date, isoDate);
assert.equal(metadata.upload_type, 'publication');
assert.equal(metadata.publication_type, 'preprint');
assert.match(metadata.description, /OpenAI Codex/);
assert.deepEqual(metadata.creators, [{ name: author }]);
assert.deepEqual(metadata.contributors ?? [], []);
assert(metadata.keywords.includes('binary quadratic forms'));
const readme = read('README.md').split(/\r?\n/);
assert.equal(readme[0], '# ' + title);
assert.equal(metadata.license, 'MIT');
assert.equal(readme[4], 'Paper 6, version ' + version + ', ' + date + '.');
assert.equal(readme[6], '**Sole responsible author** ' + author);
assert(readme.some(line => line.includes('OpenAI Codex')));
assert(read('LICENSE').includes('Copyright (c) 2026 ' + author));
const cff = read('CITATION.cff').replaceAll('\r\n', '\n');
assert.deepEqual(cff.match(/^date-released:.*$/gm), ['date-released: "' + isoDate + '"']);
assert.deepEqual(cff.match(/^license:.*$/gm), ['license: ' + metadata.license]);
assert.deepEqual(cff.match(/^  (?:year|month):.*$/gm), ['  year: 2027', '  month: 1']);
assert.deepEqual(cff.match(/^ *title:.*$/gm), ['title: "' + title + '"', '  title: "' + title + '"']);
assert.deepEqual(cff.match(/^ *version:.*$/gm), ['version: "' + version + '"']);
const abstract = JSON.parse(/^abstract: (.+)$/m.exec(cff)[1]);
assert(abstract.includes('(log x)^2 / (log_2 x)^3') && metadata.description.startsWith(abstract + ' '));
assert(abstract.includes('Theorem F') && abstract.includes('2610.00200v2'));
assert.deepEqual(cff.match(/^ *notes:.*$/gm), ['  notes: "Paper 6, preprint v' + version + ', ' + date + '."']);
assert.deepEqual(cff.match(/^ *authors:\n(?: +- .*\n)+/gm),
  ['authors:\n  - family-names: "' + author + '"\n', '  authors:\n    - family-names: "' + author + '"\n']);
console.log('ASCII, metadata and edition sync passed');

for (const file of ['verify_paper6_extensions.py', 'audit_paper6_round1.py',
    'verify_paper6_qcurve.py', 'audit_qcurve_lemma20.py', 'verify_v4.py',
    'verify_v5_dichotomy_effective.py', 'verify_v52_margins.py']) {
  // Ignore PYTHONOPTIMIZE so the finite checks always execute their assertions.
  const result = spawnSync(python, ['-E', '-B', 'scripts/' + file], { stdio: 'inherit' });
  if (result.error) throw result.error;
  console.log(file + " exit=" + result.status);
  assert.equal(result.status, 0, file + ' failed');
}
console.log('All checks passed.');
