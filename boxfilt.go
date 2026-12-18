package nanowarp

type boxfilt struct {
	ring      []float64
	n, j, len int
	avg       float64
}

func boxfiltNew(length int) *boxfilt {
	f := &boxfilt{}
	f.n = length
	f.len = length
	f.ring = make([]float64, 2*length)
	f.j = 0
	return f
}

func (f *boxfilt) Resize(n int) {
	if n > f.len {
		panic(`n > len`)
	}
	f.n = n
	f.j = 0
}

func (f *boxfilt) Reset() {
	f.j = 0
	clear(f.ring)
	f.avg = 0
}

func (f *boxfilt) Insert(v float64) {
	conj := func(j int) int { return (j + f.n) % f.n }
	f.avg += (v - f.ring[f.j]) / float64(f.n)
	f.ring[f.j] = v
	f.ring[conj(f.j)] = v
	f.j++
	f.j = conj(f.j)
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
