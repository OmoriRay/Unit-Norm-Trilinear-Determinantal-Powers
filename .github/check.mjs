import assert from 'node:assert/strict';
import { openSync, closeSync, readFileSync, mkdirSync, writeFileSync } from 'node:fs';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { resolve } from 'node:path';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const version = '2.0.0';
const date = '2026-12-30';
const read = path => readFileSync(path, 'utf8');
for (const path of ['.github/check.mjs', 'scripts/verify_certificates.py',
                    'README.md', 'CITATION.cff', '.zenodo.json', 'LICENSE']) {
  assert(readFileSync(path).every(b => b < 128), 'non-ASCII ' + path);
}
const source = readFileSync('paper/main.tex');
assert(source.equals(readFileSync('paper/tlms-submission.tex')), 'edition mismatch');
assert(source.every(b => b < 128), 'non-ASCII TeX');
const tex = source.toString();
assert.deepEqual(tex.match(/\\author\{[^}]*\}/g), ['\\author{omoriray}']);
for (const token of ['hypertexnames=false', 'Methodology and AI Assistance Disclosure',
                    '\\date{v' + version + ', 30 December 2026}', '\\appendix',
                    '\\label{optimal}', '\\label{sextic}', '\\label{completion}',
                    ...Array.from('ABCD', c => 'Theorem ' + c + '.')]) {
  assert(tex.includes(token), token);
}
assert(!/scripts[\\/]|verify_certificates|\.github/.test(tex));
const refs = [...tex.matchAll(/\\bibitem\{([^}]+)\}/g)].map(m => m[1]);
const cited = [...tex.matchAll(/\\cite(?:\[[^\]]+\])?\{([^}]+)\}/g)]
  .flatMap(m => m[1].split(','));
assert(refs.length >= 14 && refs.length <= 18);
assert.equal(new Set(refs).size, refs.length);
assert.deepEqual(new Set(refs), new Set(cited));
const metadata = JSON.parse(read('.zenodo.json'));
assert.deepEqual(metadata.creators, [{name: 'omoriray'}]);
assert.equal(metadata.version, version);
assert.equal(metadata.publication_date, date);
const citation = read('CITATION.cff');
assert(citation.includes(metadata.title));
for (const key of ['version: "' + version + '"', 'date-released: ' + date]) {
  assert.equal(citation.split(/\r?\n/).filter(line => line.trim() === key).length, 2, key);
}
assert(read('LICENSE').startsWith('MIT License'));
const readme = read('README.md');
assert(readme.includes(metadata.title));
for (const path of ['README.md', 'scripts/verify_certificates.py']) {
  assert(read(path).includes('v' + version + ' (' + date + ')'), path);
}

function run(program, args) {
  const path = '.cache/' + program + '.log';
  const fd = openSync(path, 'w');
  const result = spawnSync(program, args, {stdio: ['ignore', fd, fd]});
  closeSync(fd);
  if (result.error) throw result.error;
  const output = read(path);
  process.stdout.write(output);
  assert.equal(result.status, 0, program + ' failed');
  return output;
}


mkdirSync('.cache', {recursive: true});
const report = run('python', ['scripts/verify_certificates.py']);
const [, checks, mutations] = report.match(/PASS: (\d+) exact checks, (\d+) mutations rejected\s*$/);
assert(readme.includes(Number(checks).toLocaleString('en-US') + ' exact checks and ' +
                      mutations + ' rejected mutations'));
const config = resolve('.cache/fonts.conf');
writeFileSync(config, '<fontconfig></fontconfig>\n');
process.env.FONTCONFIG_FILE = config;
for (const name of ['main', 'tlms-submission']) {
  const base = 'paper/' + name;
  const output = run('tectonic', ['--only-cached', '--keep-logs', base + '.tex']);
  const log = read(base + '.log');
  assert(!/warning:|error:|overfull|underfull/i.test(output), name);
  assert(!/Warning:|Overfull|Underfull|^!/im.test(log), name);
  const pages = Number(log.match(/Output written on .*?\((\d+) pages/)?.[1]);
  assert.equal(pages, 23, name + ' page count');
  assert(readme.includes(pages + ' pages'));
  assert.equal(readFileSync(base + '.pdf').subarray(0, 5).toString(), '%PDF-');
  console.log('PASS', name, pages, 'pages');
}
console.log('PASS release checks');

