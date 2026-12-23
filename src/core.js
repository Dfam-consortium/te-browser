// Everything except the CoMSA format, whose decoder is GPL
import {TEBrowser} from './browser.js'

export {TEBrowser, registerTrack} from './browser.js'
export {registerAlignmentFormat} from './formats/load.js'
export {parseStockholm, parseAlignedFasta, parseBed} from './formats/text.js'
export {Track} from './tracks/track.js'
export {FeatureTrack} from './tracks/features.js'
export {Msa} from './msa.js'
export {dfamTracks} from './dfam.js'

/** Create a browser in `container` and load `config`. See README.md for the options. */
export const createBrowser = (container, config) => new TEBrowser(container, config).load()
