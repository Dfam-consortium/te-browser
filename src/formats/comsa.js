import {registerAlignmentFormat} from './load.js'

// CoMSA is optional (its decoder is GPL): the module is only fetched when such a file is opened.
registerAlignmentFormat({
    name: 'comsa',
    test: ({name}) => /\.s?msac$/i.test(name),
    open: async (bytes, name) => (await import('../../comsa/comsa.js')).openComsa(bytes, name)
})
