package nanowarp

import (
	"io"
	"math"

	"github.com/neputevshina/nanowarp/dspio"
)

// ResampleProcess is a stupid 6-sample B-spline interpolator.
// Even without upsampling.
func ResampleProcess(rd dspio.SignalReader, wr dspio.SignalWriter, phasor *Phasor) error {
	const maxstretch = 32
	const rad = 3
	const blocksize = 1024

	inc, outc := 0.0, 0.0
	j := 0.0
	nch := rd.NchRead()
	in := make2[float64](nch, blocksize+rad*2)
	out := make2[float64](nch, blocksize*maxstretch)
	knife := make([][]float64, nch)

	prevblocksize := blocksize - rad
	var err error
	for {
		for ch := range nch {
			copy(in[ch][:rad], in[ch][prevblocksize-rad:])
			knife[ch] = in[ch][rad:]
		}
		prevblocksize, err = rd.SignalRead(nil, knife)
		if err != nil {
			if err == io.EOF {
				err = nil
			}
			return err
		}
		if j == 0 {
			for ch := range nch {
				fill(in[ch][:rad], in[ch][rad])
			}
		}

		outc = j
		inc = phasor.ReverseSample(outc)
		i := inc
		for ; i-inc < float64(prevblocksize); j++ {
			if j-outc > float64(len(out[0])) {
				return dspio.ErrSpillover
			}
			for ch := range nch {
				var sa [6]float64
				// Note that we read into in[][3:], but resample from in[][0:].
				copy(sa[:], in[ch][:prevblocksize+rad][int(i-inc):])
				_, x := math.Modf(i - inc)
				out[ch][int(j-outc)] = bsplinemix(sa, x)
			}
			i = phasor.ReverseSample(j)
		}

		for ch := range nch {
			knife[ch] = out[ch][:int(j-outc-1)]
		}
		_, err = wr.SignalWrite(nil, knife)
		if err != nil {
			return err
		}
	}
	// This function is expected to exit when io.EOF is encountered.
}

// bsplinemix is a 6-point B-spline interpolation.
//
// Based on implementation by Olli Niemitalo.
// See “Polynomial Interpolators for High-Quality Resampling of Oversampled Audio”,
// commonly named as “deip.pdf”, pages 39-40.
func bsplinemix(sa [6]float64, x float64) float64 {
	y := func(i int) float64 { return sa[2+i] }

	ym2py2, ym1py1 := y(-2)+y(2), y(-1)+y(1)
	y2mym2, y1mym1 := y(2)-y(-2), y(1)-y(-1)
	sixthym1py1 := 1 / 6.0 * ym1py1
	c0 := 1./120*ym2py2 + 13./60*ym1py1 + 11./20*y(0)
	c1 := 1./24*y2mym2 + 5./12*y1mym1
	c2 := 1./12*ym2py2 + sixthym1py1 - 1./2*y(0)
	c3 := 1./12*y2mym2 - 1./6*y1mym1
	c4 := 1./24*ym2py2 - sixthym1py1 + 1./4*y(0)
	c5 := 1./120*(y(3)-y(-2)) + 1/24*(y(-1)-y(2)) + 1./12*(y(1)-y(0))
	return ((((c5*x+c4)*x+c3)*x+c2)*x+c1)*x + c0
}
