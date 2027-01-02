package main

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"log"
	"math"
	"os"
	"os/exec"
	"os/signal"
	"path"
	"path/filepath"
	"runtime"
	"runtime/debug"
	"runtime/pprof"
	"slices"
	"strconv"
	"strings"

	"github.com/neputevshina/nanowarp"
	"github.com/neputevshina/nanowarp/dspio/wavio"
	"github.com/neputevshina/nanowarp/oscope"
)

var println = fmt.Println

var progress = flag.Bool("p", true, "Display progress bar.")
var cpuprofile = flag.String("cpuprofile", "", "Write cpu profile to `file`.")
var finput = flag.String("i", "", "Input WAV (or anything else, if ffmpeg is present) `path`.")
var foutput = flag.String("o", "", "Output WAV `path`.")
var from = flag.Float64("from", 1, "Source `BPM`.")
var to = flag.Float64("to", 1, "Target `BPM` or stretch factor if -from is not set.")
var st = flag.Float64("st", 0, `Pitch shift in semitones.`)
var fst = flag.Float64("fst", 0, `Formant shift in semitones.`)
var pf = flag.Bool("pf", false, `Preserve formants.`)
var fspr = flag.Int("fspr", 15, `Formant sparsity.`)
var onsets = flag.Bool("onsets", false, "Output displaced onsets only.")
var resets = flag.Int("resets", 0, `Time and phase resets behavior.`)
var q = flag.Int("q", 0, `Quality.`)
var poolms = flag.Int("poolms", 200, `Time of onset detection bucket in milliseconds.`)
var ri = flag.Int("ri", 8, `PGHI tonal ridge length.`)
var ifr = flag.Int("if", 2, `PGHI tonal ridge radius.`)
var timemappath = flag.String("timemap", "", `Path to timemap file in rubberband program format.`)
var flac = flag.Bool("flac", false, `Not implemented. Output FLAC encoded file.`)
var experiment = flag.Int("experiment", 0, "DON'T USE: run a `number`ed experiment instead of nanowarp.")
var triplefix = flag.Int("triplefix", 0, `Behavior of limiting of local group delay.`)
var nfft = flag.Int("nfft", 3600, "Base window size at 48000 Hz sample rate.")
var tl = flag.Int("tl", 6, "Transient length in frames.")
var th = flag.Int("th", 5, `PGHI transient ridge height.`)
var project = flag.String("project", "", `Output tab-separated envelope of stretch coefficients for the input audio to stdout.`)
var memprofile = flag.String("memprofile", "", "write memory profile to `file`")
var version = flag.Bool("version", false, "print nanowarp version")
var picowarp = flag.Bool("picowarp", false, "preview picowarp")

var versionString string

func init() {
	buildinfo, _ := debug.ReadBuildInfo()
	versionString = fmt.Sprint(`nanowarp `, buildinfo.Main.Version, ` (`, runtime.Version(), `)`)
	flag.Usage = func() {
		fmt.Fprint(flag.CommandLine.Output(),
			versionString, `
Audio time stretching algorithm
https://github.com/neputevshina/nanowarp
Copyright 2025-2027 neputevshina
Licensed under the Apache License, Version 2.0.

Basic usage:
  -i path
	Input WAV (or anything else, if ffmpeg is present) path.
  -o path
	Output WAV path. If empty will be generated from input path.
  -from BPM
	Stretch factor denominator (scan speed numerator) or source BPM. (default 1)
  -to BPM
	Stretch factor numerator (scan speed denominator) or target BPM. (default 1)
  -st float
	Pitch shift in semitones.
  -fst float
	Formant shift in semitones.
  -pf
	Preserve formants while changing pitch.
  -fspr int
	Sparsity (inverse of envelope) of formant shifting. Valid range is from 3 to 450.
	Default is 15.
  -timemap string
	Path to timemap file in rubberband program format.
	Each line is a pair of two integers, separated by space.
	First integer is an input sample index, second is an output sample index.
	Unlike rubberband, specifying total duration is not needed, but last pair
	must be a pair of input sample index and a last output sample index.
	Time map must be functional. Output index of any breakpoint can't be
	less than that of any previous breakpoint.

Quality and behavior:
  -q int
	Set algorithm quality.
	-1: Use greedy PGHI approximation. Less transparent, 20% faster.
	0:  Use PGHI.
  -resets int
	Time and phase resets:
	-2: Don't perform transient separation, output raw PVDR without phase resets.
	-1: Use original phase when not stretching.
	    Introduces clicky artifacts but cleanest for transient-heavy material.
	    Best numerical stability because of resets.
	0:  When not stretching, advance phase for harmonic components,
	    use original phase otherwise.
	    Very little to no artifacts, but noticeable slight loss in clarity.
  -nfft int
	Base window size in samples at 48000 Hz. 
	Discriminates between bass and pulsation.
	Gets corrected for input sample rate.
	Lower values give more clarity at the cost of increasing lowest possible note.
	The correct value tends to correspond to half of the frequency
	of the lowest fundamental in the signal.
	Try values in range 3000–4096.
	Default is 3600.
  -poolms int
	Time of onset detection bucket in milliseconds.
	Minimum amount of time between two consecutive transient detections. 
	Default is 200.
  -ri int
	Minimum amount of time bins a trajectory must travel in total
	to be considered tonal.
	Lower values — more tonal preservation and less transient clarity.
	Higher values — more transient preservation and more interrupts.
	Default is 8.
  -if int
	Maximum radius of influence of each detected tonal trajectory.
	Phase never be reset at this number of bins around the ridge.
	Higher values compromise transient quality over tonal quality.
	Default is 2.
  -tl int
	Length of a major transient in number of grains.
	Limits the LGD spill at each phase reset.
	At large values, most of the signal will be remained intact, but
	timing issues will occur.
	Maximum practical amount is 6 (nanowarp.WarperOverlap), minimum practical is 2.
	Please note that this setting is competing with -poolms, set it up accordingly.
	Default is 6.
  -triplefix
	Behavior of limiting of magnitude spectrum by local group delay.
	Tries to bring back horizontal consistency that was lost at the stretch.
	On extreme stretches it mitigates transient triplication.
	0 fully disables it.
	1 expects that LGD is related to magnitude and shapes it accordingly.
	2 is a square root of 1.
	3 is a simple linear model.
	When it's disabled, Nanowarp sounds colder, harsher, but more believable and true to original.
	If set to 2 it sounds smoother, leaves feelings intact, but sounds obviously manipulated, 
	and plastic in a pleasant and musical way.
	1 is somewhere in between, probably how it should sound.
	Default is 0.
  -th
	Minimum amount of frequency bins a trajectory must travel in one frame to be destroyed.
	Lower values — more vibrato will be detected as transients.
	On 1 only steady sinusoidal trajectories will be considered tonal.
	Default is 5.

Utility:
  -p
  	Display progress bar. (default true)
  -version
  	Print version of nanowarp.

Debug:
  -cpuprofile file
	Write cpu profile to file.
  -memprofile file
	Write memory profile to file.
  -onsets
	Output displaced onsets only.
  -project string
  	Output tab-separated envelope of stretch coefficients to stdout.
  	If “i”, will output in input (non-warped) timescale, if “o” will 
  	output in warped timescale for a stretched audio.
  -experiment number
	DON'T USE: run a numbered experiment instead of nanowarp.
  -flac
	Not implemented. Output FLAC encoded file instead of float32 WAV.
  -picowarp
	Preview behavior of Picowarp. Equivalent to “-q -1 -resets -2 -triplefix 2”
`)
	}
	flag.Parse()
}

func main() {
	if *version {
		fmt.Fprintln(os.Stderr, versionString)
		return
	}

	var err error
	if *cpuprofile != "" {
		fmt.Fprintln(os.Stderr, `profiling cpu`)
		f, err := os.Create(*cpuprofile)
		if err != nil {
			log.Fatal("could not create CPU profile: ", err)
		}
		defer f.Close()
		if err := pprof.StartCPUProfile(f); err != nil {
			log.Fatal("could not start CPU profile: ", err)
		}
		defer pprof.StopCPUProfile()
	}
	if *memprofile != "" {
		fmt.Fprintln(os.Stderr, `profiling memory`)
	}

	if *finput == "" {
		flag.Usage()
		os.Exit(1)
	}

	wsr, file := INeedAWav(*finput)

	generateOutSuffix := func() string {
		pitchSuffix := ""
		if *st != 0 {
			pitchSuffix = fmt.Sprintf("%+.2fst", *st)
		}

		if *from > 1 {
			return fmt.Sprintf("%g→%g%s", *from, *to, pitchSuffix)
		} else if math.Abs(*st) > 0 {
			return fmt.Sprintf("%s", pitchSuffix)
		} else {
			return fmt.Sprintf("%.4fx%s", *to, pitchSuffix)
		}
	}
	generateOutName := func(dir, fn string) string {
		return path.Join(dir, fmt.Sprintf("%s-%s", generateOutSuffix(), fn))
	}
	if *foutput == "" {
		*foutput = generateOutName(path.Dir(*finput), path.Base(file.Name()))
	} else {
		fi, err := os.Stat(*foutput)
		if err == nil && fi.IsDir() {
			*foutput = generateOutName(*foutput, path.Base(file.Name()))
		}
	}

	props := wsr.Properties()

	inputLength := float64(props.Samples)

	// Phase ramp generation.
	var bps []nanowarp.Phasorpoint
	var pt []nanowarp.Breakpoint
	var fsh []nanowarp.Breakpoint
	var fspa []nanowarp.Breakpoint

	var timemapfile *os.File
	if *timemappath != "" {
		timemapfile, err = os.Open(*timemappath)
		if err != nil {
			panic(err)
		}
		bs, err := io.ReadAll(timemapfile)
		if err != nil {
			panic(err)
		}
		lines := bytes.SplitSeq(bs, []byte("\n"))
		for l := range lines {
			n := len(bps)
			ib, jb, ok := bytes.Cut(l, []byte(` `))
			if !ok {
				panic(fmt.Sprint(`malformed index pair at line `, n))
			}
			// 53 is the lossless integer resolution of float64 in bits.
			// In an unlikely event some of indexes got greater
			// than 9 quadrillion (which at 48000 Hz is ≈6000 years),
			// strconv will catch it.
			i, err := strconv.ParseInt(string(ib), 10, 53)
			if err != nil {
				panic(fmt.Sprint(`first element of pair is invalid number, line `, n))
			}
			j, err := strconv.ParseInt(string(jb), 10, 53)
			if err != nil {
				panic(fmt.Sprint(`second element of pair is invalid number, line `, n))
			}
			bps = append(bps, nanowarp.Pp(float64(j), float64(i)))
		}
	} else {
		if *from > 1 {
			*to = *from / *to
		}
		if *to <= 0 {
			flag.Usage()
			os.Exit(1)
		}
		bps = []nanowarp.Phasorpoint{nanowarp.Pp(0, 0), nanowarp.Pp(inputLength**to, inputLength)}
	}
	slices.SortFunc(bps, func(a, b nanowarp.Phasorpoint) int {
		return int((a.I - b.I) / math.Abs(a.I-b.I))
	})
	phasor, err := nanowarp.NewPhasor(bps)
	if err != nil {
		panic(err)
	}

	pt = []nanowarp.Breakpoint{nanowarp.Bp(0, *st), nanowarp.Bp(bps[len(bps)-1].J, 0)}
	pitch, err := nanowarp.NewEnvelope(pt)

	if *pf {
		fsh = []nanowarp.Breakpoint{nanowarp.Bp(0, -*st+*fst), nanowarp.Bp(bps[len(bps)-1].J, 0)}
	} else {
		fsh = []nanowarp.Breakpoint{nanowarp.Bp(0, *fst), nanowarp.Bp(bps[len(bps)-1].J, 0)}
	}
	formants, err := nanowarp.NewEnvelope(fsh)

	fspa = []nanowarp.Breakpoint{nanowarp.Bp(0, float64(*fspr)), nanowarp.Bp(bps[len(bps)-1].J, 0)}
	sparsity, err := nanowarp.NewEnvelope(fspa)

	var pch chan nanowarp.Progress
	if *progress {
		pch = make(chan nanowarp.Progress)
	}

	if *picowarp {
		*q = -1
		*resets = -2
		*triplefix = 2
	}

	opts := nanowarp.DefaultOptions()
	opts.Onsets = *onsets
	opts.Quality = *q
	opts.Resets = *resets
	opts.Progress = pch
	hp := &opts.Hyperparams
	hp.PickingMs = *poolms
	hp.ScalePool = false
	hp.InfluenceRadius = *ifr
	hp.LongRidgeLength = *ri
	hp.TriplicationFix = *triplefix
	hp.BaseNFFT = *nfft
	hp.TransientLength = *tl
	hp.HighRidgeHeight = *th

	var exit chan struct{}
	if *progress {
		exit = make(chan struct{})
		pb := startProgress(os.Stderr, float64(props.Samplerate))
		go func() {
			for bp := range pch {
				if bp.Current == bp.End {
					close(pch)
				}
				pb.Set(bp.Current, bp.End)
				fmt.Fprint(os.Stderr, " ", bp.Process)
			}
			fmt.Fprintln(os.Stderr)
			exit <- struct{}{}
		}()
	}

	tsm := nanowarp.New(props.Samplerate, props.Nch, opts)
	nvls := nanowarp.Envelopes{
		Pitch:    pitch,
		Formant:  formants,
		Sparsity: sparsity,
	}

	// Analysis, not warping.
	if *project != `` {
		if *project != `i` && *project != `o` {
			panic(`-project can be only “i” or “o”`)
		}
		wsr.Rewind()

		nvlp, err := tsm.Project(context.Background(), &withlength{wsr}, phasor, nvls, *project == `o`)
		if err != nil {
			panic(err)
		}
		nvlp.Mutate(func(bs []nanowarp.Breakpoint) []nanowarp.Breakpoint {
			for _, b := range bs {
				fmt.Printf("%d\t%f\n", uint64(b.J), 1/b.V)
			}
			return bs
		})

		os.Exit(0)
	}

	// Open the temporary output and delete it if interrupted.
	outfile, err := os.CreateTemp(path.Dir(*foutput), "~nanowarp_*.wav.part")
	untmp := func() {
		_ = outfile.Close()
		_ = os.Remove(outfile.Name())
	}
	defer untmp()
	if err != nil {
		panic(err)
	}
	irq := make(chan os.Signal, 1)
	signal.Notify(irq, os.Interrupt)
	go func() {
		<-irq
		untmp()
		os.Exit(0)
	}()

	wsw, err := wavio.NewEncoder(outfile, props.Samplerate, props.Nch, wavio.FormatFloat, 32)
	if err != nil {
		panic(err)
	}

	// Check if the file was warped before by us, give a warning.
	info, err := wsr.InfoChunk()
	if err != nil {
		panic(err)
	}
	if enc := info[[4]byte{'I', 'S', 'F', 'T'}]; strings.Contains(enc, "nanowarp") {
		fmt.Fprintln(os.Stderr, `Warning: this file was already processed with`, enc)
	}

	// Write process information to output.
	buildinfo, _ := debug.ReadBuildInfo()
	isft := fmt.Sprint(`nanowarp `, buildinfo.Main.Version)
	bs, err := json.Marshal(opts)
	if err != nil {
		panic(err)
	}
	err = wsw.WriteInfo(map[[4]byte]string{
		{'I', 'S', 'F', 'T'}: isft,
		{'I', 'C', 'M', 'T'}: string(bs),
	})
	if err != nil {
		panic(err)
	}

	wsr.Rewind()
	// Warping.
	err = tsm.Process(context.Background(), &withlength{wsr}, wsw, phasor, nvls)
	if err != nil {
		panic(err)
	}

	err = wsw.Close()
	if err != nil {
		panic(err)
	}
	err = file.Close()
	if err != nil {
		panic(err)
	}

	if exit != nil {
		<-exit
	}

	if *memprofile != "" {
		f, err := os.Create(*memprofile)
		if err != nil {
			log.Fatal("could not create memory profile: ", err)
		}
		defer f.Close() // error handling omitted for example
		runtime.GC()    // get up-to-date statistics
		// Lookup("allocs") creates a profile similar to go test -memprofile.
		// Alternatively, use Lookup("heap") for a profile
		// that has inuse_space as the default index.
		if err := pprof.Lookup("heap").WriteTo(f, 0); err != nil {
			log.Fatal("could not write memory profile: ", err)
		}
	}

	// Moving the temporary output to real one.
	err = os.Rename(outfile.Name(), *foutput)
	if err != nil {
		panic(err)
	}
	oscope.Dump(nil, "./pics")
}

type withlength struct {
	*wavio.Decoder
}

func (w *withlength) Length() int { return w.Properties().Samples }

func INeedAWav(fp string) (wavr *wavio.Decoder, file *os.File) {
	var err error
	file, err = os.Open(fp)
	if err != nil {
		panic(err)
	}

	wavr, err = wavio.NewDecoder(file)
	if err != nil {
		// Try to call ffmpeg, we've probably got an MP3.
		if err == wavio.ErrNotAWav {
			_ = file.Close()

			_, err = exec.LookPath(`ffmpeg`)
			if err != nil {
				fmt.Fprintln(os.Stderr, `can process only WAV files without ffmpeg`)
				os.Exit(1)
			}

			s2, err := filepath.Abs(fp)
			if err != nil {
				panic(err)
			}

			ex := path.Join(os.TempDir(), path.Base(s2)) + `.wav`
			_, xerr := os.Stat(ex)
			if !errors.Is(xerr, os.ErrNotExist) {
				// Already converted
				file, err = os.Open(ex)
				if err != nil {
					panic(err)
				}
				wavr, err = wavio.NewDecoder(file)
				if err == nil {
					return
				}
				// Broken, reconvert
			}

			cmd := exec.Command(`ffmpeg`, `-v`, `warning`, `-y`, `-i`, s2, `-acodec`, `pcm_f32le`, ex)
			cmd.Stderr = os.Stderr
			cmd.Stdout = os.Stdout
			err = cmd.Run()
			if err != nil {
				if _, ok := err.(*exec.ExitError); ok {
					os.Exit(1)
				} else {
					panic(err)
				}
			}

			file, err = os.Open(ex)
			if err != nil {
				panic(err)
			}
			wavr, err = wavio.NewDecoder(file)
			if err != nil {
				panic(err)
			}
		}
	}
	return
}
