# Nanowarp
Studio-grade audio time stretching algorithm.

Root package is Nanowarp library, cmd/nanowarp is CLI.

## Installation

```
go get github.com/neputevshina/nanowarp
```


## nanowarp CLI: Installation and usage

Please note that `@latest` installs the last tagged version (e.g. v0.8.4), not the latest commit in master.

**Installation without cgo is possible, but not recommended, as the performance will suffer significantly.**

### Linux
You are expected to have a working C compiler in your system.

1. Install [Go](https://go.dev/). Installing from package managers is not recommended.
2. In terminal
```
CGO_ENABLED=1 go install github.com/neputevshina/nanowarp/cmd/nanowarp@latest
```

### Windows
This is the optimal way to get a fast build without installing a multi-gigabyte Visual Studio.

1. Install [MSYS2](https://www.msys2.org/).
2. Open “UCRT64” application.
3. Install gcc and go.
```
pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-go
```
4. Install Nanowarp
```
CGO_ENABLED=1 go install github.com/neputevshina/nanowarp/cmd/nanowarp@latest
```

`nanowarp` will be compiled as a native Windows application.
Use UCRT64 command prompt each time you need to use `nanowarp` 
(paths in msys2 use forward slashes and C:\ is `/c/`). 
For use in `cmd.exe`/Powershell add GOBIN of this environment 
(typically `C:\msys64\home\user\go\bin`) to your Windows' [PATH](https://www.java.com/en/download/help/path.html).

As mentioned above, it is entierly possible to install nanowarp without cgo.
In this case you can use a native Windows Go installation and install it through 
cmd/Powershell without `CGO_ENABLED=1`.

### macOS
Install Xcode, then follow Linux guide.

### Usage
```
nanowarp -i inputfile.wav -to <stretch> [-o outputfile.wav]
```
or
```
nanowarp -i inputfile.wav -from <bpm> -to <bpm> -st <semitones> [-o outputfile.wav]
```
or
```
nanowarp -i inputfile.wav -timemap <time map file> [-o outputfile.wav]
```

Consult 
```
nanowarp -help
```
to get the list of available options.

## Usage suggestions
- Default settings of the algorithm are tuned to give best possible quality for any material.
- `-pf -fspr <whatever the largest size available>` can be used for pitchdowns to preserve tonal balance. 
  Because formant shifting is literally re-equalization, and sparsity is the width of each “bell EQ” point.
- `-ri` and `-poolms` should be used together. If you are using shorter transient detection times,
  consider shortening tonal trajectory times too, will make interruptions problem better. 
  If you are going to make transient detection time equal to NFFT (≈75 ms), `-ri=7` gives less interruptions than default 8.
- `-triplefix` should be used for extreme (>4x) stretch times. Consider disabling onset detection for 
  such cases (`-resets -2`).


## Known issues
- “Ghosts” of the signal on formant shifting. Obviously something is wrong.
- It really hates detecting transients in guitars. Bass guitars too. Expect smudged attacks sometimes.
- Interruptions. Most noticeable on speedups of full songs without drums and long vocals, like *Макsим — Отпускаю* to 0.75x.
  You can exchange time accuracy for less interrupts by greatly increasing transient length `-tl` from 6 to e.g. 10 or 12.
  Possible fixes:
  - On shrinks make analysis hop size constant and change synthesis hop size. Requires generating dual windows on the fly.
  - Just increase the overlap on shrinks twice.
  - Read and analyze grains as for N*X stretch coefficient, where this result is the nearest value greater than 1, and drop every
    Nth frame.
- On default -tl: tempo swinging due to large transient bypass size. Try *monica.com — frog* at the end.
- On small -tl: microtransient sharpness losses on tonal material. Pure vocals are totally smudged. 
  Comically bad result on fast-tempo cymbals (e.g. *TOMORA — SOMEWHERE ELSE* ca. 2:50), 
  which is true for almost all time-stretching algorithms.
- Very loud or noisy tracks might get mushy. Try using -q -1 if results sounds bad.
- [Energy losses (on example of log sweep)](https://mega.nz/file/7qAWXILb#QFsFQkHeCRD8osJMlS_QbFvgPVvKC8_Eqz4VPI0lsS0) are compensated by EQing,
  pure tones will recieve an unwanted gain increase (≈2 dB @ 2x, increases with stretch factor).
  Speedups are not compensated.


## Implementation
Nanowarp is a “phase vocoder done right”[1] type of algorithm where partial derivatives 
of phase are obtained through time-frequency reassignment[2]. This way accurate phase-time 
advance can be obtained using only one windowed grain instead of two for simplicity.

Nanowarp consists of three main processes: onset detection, warping and resampling. 
All three are performed in parallel. 
Current implementation performs calculations in 64-bit floats and is not vectorized 
(read “4 to 10 times slower than it should be”).

A phase ramp based on target coefficients for the entire output signal is generated. 
Onsets are detected using a variant of Superflux method[3]. If onset is detected, phase ramp 
will have a derivative (scan speed) of 1 in a region around detected onset. Starting points 
of these sample regions are scaled by the stretch size, and points between regions are 
linearly interpolated.

While onsets are detected, the large-grained (nfft=3600@48kHz by default) PVDR is applied, 
using phase ramp curve for input sample indexes. PVDR is applied in two steps: first, integration directions (arrows) are detected.
If `Quality` parameter set to -1, Nanowarp uses faster greedy local maximum arrow detection instead of PGHI, which uses priority queue.
Sources of these arrows (ridges) are extracted too. Then, phase is accumulated from partial derivatives by interpreting the arrows. 
If current frame speed is 1, phase accumulator is reset, except ridges from previous 
frame with their regions of influence, which are accumulated further.

Like in original implementation of PVDR, FFT is oversampled by factor of 2 with zero-padding. 
Stereo coherence is obtained through stretching mono and adding complex phase difference of 
respective side channels after stretching back[4].

Transient triplication, characteristic to all PVDRs, is mitigated by reshaping the magnitude 
buffer by log difference between stretched LGD[2] and stretched and truncated LGD.
This mechanism can be enabled using the Hyperparams.TriplicationFix parameter or 
`-triplefix` flag in CLI.
It is disabled by default because of controversial (at least to my ears) effects on quality.

Pitch shifting is done through stretching and resampling. Stretch phasor is modified according to
the pitch envelope, which is then compensated in the resampler. The resampler is a 30-point fractional delay sinc filter bank 
streaming resampler and has <-120dB of aliasing under 10 kHz and mirrors the region above that threshold. 
Occasional ≈-70dB artifacts due to phasor rounding errors are present.

Envelope estimation for formant shifting is done using a simplified SuperVP's true envelope algorithm[5]
where instead of cepstrum, a simple box blur is used. Due to repeated application for maximizing, 
blur effectively converges to an approximation of gaussian. 
Warping of the envelope is performed using the 6-point B-spline interpolator.

The algorithm does not depend on input signal level (there are no absolute thresholds) 
and does not use any type of psychoacoustics methods (e.g. masking) except onset detection.

The algorithm is calibrated for 48000 Hz, stereo. It supports any sample rate and number of channels, 
but currently sounds best on audio data with aforementioned parameters.

## Demos
**Disclamer: the following collection of files contains results based on copyrighted material, for which I own no rights.
  Short snippets of processed copyrighted material to illustrate the quality of a research algorithm on
  real-world material might be considered fair use.**

[Listen here](https://mega.nz/folder/ayZwxaAA#pcw2-oE-lwXRmPC6g4fg6w).


## Notes and todo
- [ ] context.Context in each process.
- [ ] Phasor and Envelope are GrainSeekers.
- [x] Parallel detection and warping.
- [ ] Speed-up and improve the frequency response of the resampler.
- [ ] Improve onset detection.
- [x] Check the pitched phasor bending, it adds more interruptions than expected??? 
  - This is about phasorStream and phasor before introduction of it. 
    Diff of output indexes of both gives only small amount of places where they don't match.
- [x] Extract pffft to an independent package.
- [ ] Remove Cgo dependency. See https://github.com/neputevshina/pffft
- [ ] AIFF support in dspio/wavio. Difference with WAV is only in byte order and some headers.
- [x] Save and reuse lookahead FFT result to conserve resources.
- [x] Give PGHI LGD-limited magnitudes if LGD limiter is enabled. Make stretched spectrogram plausible
      by correctly shaping the $|\nabla\varphi|$ and multiplying it with $|X|$. 
      *Technically done but in reality it's almost impossible*.
- [ ] Calibrate warper's base nfft and LGD and CIF formulas. Again.
- [ ] Input NaN detection and removal.
- [ ] Extract dspio/wavio to an independent package.
- [ ] Hypothesis: OfflineGrainReader and OfflineToOfflineGrainWriter to be removed. 
      Plain GrainReader and RegularToOfflineGrainWriter can be paired.
- [ ] [Use a better H for PGHI.](https://arxiv.org/pdf/2604.25681)
- [ ] Is it possible to make -q -1 be identical to PGHI?
- [ ] Refactor the code to be easier to read: clearly differentiate 
      between inputs and ouputs in buffer-heavy code.
-----
- Rewrite both PFFFT and nanowarp to [avo](https://github.com/mmcloughlin/avo). Figure out what to do with aarch64.
- Use [Accelerated Griffin-Lim](https://arxiv.org/pdf/2306.12504) before the transients instead of tonal bypass. 
  An implementation is somewhere in commit history (probably around late spring-early summer 2026) 
  and last time it failed probably because of breaking COLA. Now with correct dual window generation 
  this shouldn't be a problem.
- Idea: harmonic phase locking. Propagate phase vertically from detected ridges by harmonics. Dilated 
  traces (-if) will work perfectly for that.
- Currently used onset detector is very good but this thing can always be improved. Please fix guitars.
- We need a regression testing GitHub CI.
- Discrete partial phase derivatives may perform better than reassignment.
- cmd/nanowarp: FLAC output (https://github.com/mewkiz/flac)
  - Use a clone of FabFilter Pro-L 2 “Modern” mode by [Tokyo Dawn Labs](https://t.me/tokyodawnlabsru/547) for limiting.
    Limit at 8x oversampling (requires a resampler).
    Use it by default for FLAC exports instead of clipping.
  - Take 64-bit dither from one of Airwindows plugins. Acknowledge Chris properly.
- cmd/nanowarp: allow cuts in timemap, force phase reset on each cut.
- cmd/nanowarp: Ableton Live Clip (.asd) to timemap converter.
- cmd/nanowarp: allow external onset detectors. ~~Already possible with right timemap, 
  algorithm does phase reset on any region with Dy = 1.~~ Nowadays it is not true.


## AI use disclosure
- `rankfilt.go` was initially translated from C++ by free ChatGPT.
- Offline modes of `GrainReader`/`GrainWriter` and some tests in `dspio` package were generated by Claude Opus (I asked a friend to do it).
- Initial (20261207) bugfixing of resample.go was done with the Claude Opus 5.5 assistance.

Everything else was written without use of AI, if not explicitly stated otherwise.

LLM-generated code is marked with `// SLOP` comments.


## Thanks
[MaxLunar](http://github.com/maxlunar) for sponsoring this project!


## References
1. [Průša, Z., & Holighaus, N. (2017). Phase vocoder done right.](https://ltfat.org/notes/ltfatnote050.pdf)

See also https://github.com/ltfat/pvdoneright and https://github.com/y-fujii/mini_pvdr

2. [Flandrin, P. et al. (2002). Time-frequency reassignment: from principles to algorithms.](https://hal.science/hal-00414583/document)
3. [Böck, S., & Widmer, G. (2013, September). Maximum filter vibrato suppression for onset detection. In Proc. of the 16th Int. Conf. on Digital Audio Effects (DAFx). Maynooth, Ireland (Sept 2013) (Vol. 7, p. 4). Citeseer.](https://www.cp.jku.at/research/papers/Boeck_Widmer_DAFx_2013.pdf)
4. [Altoè, A. (2012). A transient-preserving audio time-stretching algorithm and a real-time realization for a commercial music product.](https://thesis.unipd.it/bitstream/20.500.12608/16470/1/tesi.pdf)
5. [Röbel, A., & Rodet, X. (2005). Efficient spectral envelope estimation and its application to pitch shifting and envelope preservation.](https://hal.science/hal-01161334/document)


## Future: Use in C/C++ through Cgo

TODO C-compatible code is not yet done. It will be in nanowarp/c subdirectory.

For future compatibility with any possible Go code, you should create your own Go library, 
and then compile it to a static C-compatible library using
```
go build -buildmode=c-archive
```

According to https://github.com/draffensperger/go-interlang/, `go build` will generate 
a header with declarations for all exported functions and a compiled object file. Use
the header and link the object, no extra system headers required.

Don't use gccgo as it is obsolete.
See also [documentation on Go interop with C](https://pkg.go.dev/cmd/cgo#hdr-C_references_to_Go).
