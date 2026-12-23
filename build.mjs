// dist/te-browser.js + chunk + comsa.wasm : the library as ES modules
// dist/demo.html                          : the demo as one file that opens without a server
import {build} from 'esbuild'
import fs from 'node:fs'
import {reportViewer} from './build-viewer.mjs'

fs.rmSync('dist', {recursive: true, force: true})
const common = {bundle: true, format: 'esm', minify: true, external: ['node:fs'], target: 'es2022', logLevel: 'warning'}
await build({...common, entryPoints: {'te-browser': 'src/index.js'}, outdir: 'dist', splitting: true, chunkNames: '[name]-[hash]'})
// One readable CC0 file without the CoMSA decoder, for copying into other projects
await build({...common, minify: false, entryPoints: {'te-browser-core': 'src/core.js'}, outdir: 'dist', banner: {js: '// TE browser (CC0-1.0), built from src/core.js by build.mjs. Do not edit.'}})
fs.copyFileSync('comsa/comsa.wasm', 'dist/comsa.wasm')
// The same as a plain script, for the pages that te-report writes. This one is kept in git.
fs.writeFileSync('python/te_report/viewer.js', await reportViewer())

const html = fs.readFileSync('index.html', 'utf8')
const [, script] = /<script type="module">([\s\S]*?)<\/script>/.exec(html)
const out = await build({...common, stdin: {contents: script, resolveDir: '.', loader: 'js'}, write: false})
const b64 = f => fs.readFileSync(f).toString('base64')
const data = Object.fromEntries(['AluY', 'MIR', 'L1HS', 'SVA_F', 'DR002283232'].map(k => [k, b64(`demo/data/${k}.smsac`)]))
data.tracks = Object.fromEntries(['SVA_F', 'DR002283232'].map(k => [k, JSON.parse(fs.readFileSync(`demo/data/${k}-tracks.json`, 'utf8'))]))
const safe = s => s.replace(/<\/(script)/gi, '<\\/$1')
fs.writeFileSync('dist/demo.html', html.replace(/<script type="module">[\s\S]*?<\/script>/, () =>
    `<script>window.TE_BROWSER_COMSA_WASM=${JSON.stringify(b64('comsa/comsa.wasm'))};window.TE_DEMO_DATA=${safe(JSON.stringify(data))}</script>\n` +
    `<script type="module">${safe(out.outputFiles[0].text)}</script>`))
for (const f of fs.readdirSync('dist')) console.log(f, fs.statSync(`dist/${f}`).size)
