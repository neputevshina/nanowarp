class AudioBufferGrainSeeker {
	constructor(ab) {
		if (!(ab instanceof AudioBuffer)) {
			throw new TypeError("AudioBuffer required")
		}
		this.ab = ab
	}
	nchRead() { return ab.numberOfChannels }
	grainSeek(offset, grainlen, buffers) {
		for (ch=0;ch<ab.numberOfChannels;i++) {
			this.ab.copyFromChannel(buffers[ch], ch, offset)
		}	
	}
}
