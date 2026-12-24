package nanowarp

type boxfilt struct {
	ring      [128]float64
	n, j, len int
	avg, fn   float64
}

func boxfiltNew(length int) *boxfilt {
	f := &boxfilt{}
	f.n = length
	f.fn = float64(length)
	f.len = length
	f.j = 0
	return f
}

func (f *boxfilt) Resize(n int) {
	if n > f.len {
		panic(`n > len`)
	}
	f.n = n
	f.fn = float64(n)
	f.j = 0
}

func (f *boxfilt) Reset() {
	f.j = 0
	clear(f.ring[:])
	f.avg = 0
}

func (f *boxfilt) Insert(v float64) {
	f.avg += (v - f.ring[f.j]) / f.fn
	f.ring[f.j] = v
	f.j = (f.j + 1) % f.n
}

func (f *boxfilt) Take() (avg, delay float64) {
	return f.avg, f.ring[f.j]
}

func (f *boxfilt) Filt(v float64) float64 {
	f.Insert(v)
	avg, _ := f.Take()
	return avg
}

func (f *boxfilt) Size() int { return f.n }

/*
// Filter is a 1-dimensional filter for real values.
type Filter interface {
	// Pushes a sample into the filter.
	Insert(x float64)
	// Retrieves a sample from the filter.
	Take() (x float64)
	// Returns the size of this filter in samples.
	Size() int
	// Returns the maximum size of this filter in samples.
	Maxsize() int
	// Resets the state.
	Reset() int
	// Sets the size of this filter.
	// Panics if n is greater than the result of [Filter.Maxsize]
	// or less than or equal to 0.
	Resize(n int)
}

// Filt applies a [Filter] to the buffer.
//
// align aligns the zeroth sample of the buffer with the corresponding
// sample of the filter window.
// For example, if align is f.Size()/2, then filter gets centered.
// For symmetric FIR filters (e.g. sinc, box blur), centered means zero-phase.
//
// edges controls source of samples on edges of the buffer:
//   - 'm' mirrors previous samples of the buffer,
//   - 'r' repeats the outermost sample at the each end of the buffer,
//   - literal 0 ('\x00') zeroes edges out.
//
// Any other value of this parameter is invalid and results in panic.
//
// out and buf MAY overlap in memory.
func Filt(f Filter, out, buf []float64, align int, edges rune) {

}

// Filtfilt applies a zero-phase filtering to the buffer using a given [Filter].
//
// If [Filter] is a [Filtfilter], it calls [Filtfilter.Filtfilt] instead, which is
// assumed to be a more efficient implementation.
//
// out and buf CANNOT overlap in memory.
func Filtfilt(f Filter, out, buf []float64, align int, edges rune) {

}
*/
