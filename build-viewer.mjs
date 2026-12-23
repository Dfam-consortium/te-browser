import {build} from 'esbuild'

/** The viewer as one script that sets `teBrowser`, without the CoMSA decoder (so all of it is CC0). */
export async function reportViewer() {
    const {outputFiles: [file]} = await build({
        entryPoints: ['src/core.js'], bundle: true, format: 'iife', globalName: 'teBrowser', minify: true, target: 'es2022', logLevel: 'warning', write: false,
        banner: {js: '// TE browser (CC0-1.0), built from src/core.js by `npm run build`. Do not edit.'}
    })
    return file.text
}
