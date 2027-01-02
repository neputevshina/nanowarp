// Let's hope that shared between Go runtime and emscripten's malloc memory won't shoot me in the foot.
const wasmmem = new WebAssembly.Memory({initial: 100, maximum: 1000, shared: true})
let pffftinst = null

class AudioBufferGrainSeeker {
	constructor(ab) {
		if (!(ab instanceof AudioBuffer)) {
			throw new TypeError("AudioBuffer required")
		}
		this.ab = ab
	}
	nchRead() { return this.ab.numberOfChannels }
	grainSeek(offset, grainlen, buffers) {
		for (let ch=0;ch<this.ab.numberOfChannels;i++) {
			this.ab.copyFromChannel(buffers[ch], ch, offset)
		}
	}
}

class JsSideSignalWriter {
	buffers = null;
	constructor(nch, blocksize) {
		this.nch = nch
		this.blocksize = blocksize
	}
	nchWrite() { return this.nch }
	signalWrite(buffers) {
		this.buffers = buffers
	}
}

class PFFFT {
	constructor(inst, nfft) {
		this.instance = inst
		this.pffft = this.instance.exports.pffft_new_setup(nfft, 0) // PFFFT_REAL
	}
	enfft(seq, coef) {
		this.instance.exports.pffft_transform_ordered(this.pffft, seq.byteOffset, coef.byteOffset, 0, 0) // PFFFT_FORWARD
	}
	defft(seq, coef) {
		this.instance.exports.pffft_transform_ordered(this.pffft, seq.byteOffset, coef.byteOffset, 0, 1) // PFFFT_BACKWARD
	}
}

const makefft = async (nfft) => {
	if (!pffftinst) {
		const {instance} = await WebAssembly.instantiateStreaming(
			fetch("pffft.wasm"), { 
				js: { mem: wasmmem },
				wasi_snapshot_preview1: { // Emscripten is a cocksucker.
					fd_close: () => 0,
					fd_write: () => 0,
					fd_seek: () => 0 }})
		pffftinst = instance
	}
	return new PFFFT(pffftinst, nfft)
}

