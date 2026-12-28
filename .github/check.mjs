import assert from 'node:assert/strict';
import { openSync, closeSync, readFileSync, mkdirSync, writeFileSync } from 'node:fs';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { resolve } from 'node:path';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const read = path => readFileSync(path, 'utf8');
const source = readFileSync('paper/main.tex');
assert(source.equals(readFileSync('paper/tlms-submission.tex')), 'edition mismatch');
assert(source.every(b => b < 128), 'non-ASCII TeX');
const tex = source.toString();
assert.deepEqual(tex.match(/\\author\{[^}]*\}/g), ['\\author{omoriray}']);
for (const token of ['hypertexnames=false', 'Methodology and AI Assistance Disclosure',
                    ...Array.from('ABCD', c => 'Theorem ' + c + '.')]) {
  assert(tex.includes(token), token);
}
assert(!/scripts[\\/]|verify_certificates|\.github/.test(tex));
const metadata = JSON.parse(read('.zenodo.json'));
assert.deepEqual(metadata.creators, [{name: 'omoriray'}]);
assert(read('CITATION.cff').includes(metadata.title));
assert(read('LICENSE').startsWith('MIT License'));
assert(read('README.md').includes(metadata.title));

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
run('python', ['scripts/verify_certificates.py']);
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
  assert(pages >= 18 && pages <= 24, name + ' page count ' + pages);
  assert.equal(readFileSync(base + '.pdf').subarray(0, 5).toString(), '%PDF-');
  console.log('PASS', name, pages, 'pages');
}
console.log('PASS release checks');

