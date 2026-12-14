package wavio

import (
	"encoding/binary"
	"io"
	"math"

	"github.com/neputevshina/nanowarp/dspio"
	"golang.org/x/exp/constraints"
)

// Decoder is a WAV file decoder object.
type Decoder struct {
	// List of all second-level RIFF headers identified in a file.
	Headermap []Section

	readbuf        []byte
	seekbuf, knife [][]float64
	rs             io.ReadSeeker

	data       Section // Start of sample data in bytes
	riff       riffHeader
	bytespersa int // Bytes per each single-channel sample
	fmtchunk   fmtchunk
}

// Properties returns all relevant properties of a file.
func (r *Decoder) Properties() Properties {
	return Properties{
		Samples:    int(r.data.Size) / int(r.fmtchunk.NBlockAlign),
		Bytes:      int(r.riff.Cksize) + 8, // Count RIFFxxxx 8-byte header too
		Samplerate: int(r.fmtchunk.NSamplesPerSec),
		Nch:        int(r.fmtchunk.NChannels),
		Format:     r.fmtchunk.WFormatTag,
	}
}

// NewDecoder creates a new Reader.
func NewDecoder(rs io.ReadSeeker) (*Decoder, error) {
	r := Decoder{}
	r.rs = rs

	err := binary.Read(rs, binary.LittleEndian, &r.riff)
	if err != nil {
		return nil, err
	}
	if string(r.riff.Fourcc[:]) != `RIFF` {
		return nil, ErrNotAWav
	}

	var WAVE [4]byte
	err = binary.Read(rs, binary.LittleEndian, &WAVE)
	if err != nil {
		return nil, err
	}
	if string(WAVE[:]) != `WAVE` {
		return nil, ErrNotAWav
	}

	var fmt riffHeader
	err = binary.Read(rs, binary.LittleEndian, &fmt)
	if err != nil {
		return nil, err
	}
	if string(fmt.Fourcc[:]) != `fmt ` {
		return nil, ErrMalformed
	}

	// Get seek before fmt chunk.
	pre, err := rs.Seek(0, io.SeekCurrent)
	if err != nil {
		return nil, err
	}
	q := Section{
		Seek:   pre,
		FourCC: fmt.Fourcc,
		Size:   fmt.Cksize,
	}
	r.Headermap = append(r.Headermap, q)

	err = binary.Read(rs, binary.LittleEndian, &r.fmtchunk)
	if err != nil {
		return nil, err
	}
	// Cut unpopulated data.
	if fmt.Cksize == 16 || fmt.Cksize == 18 {
		r.fmtchunk.CbSize = 0
		r.fmtchunk.WValidBitsPerSample = 0
		r.fmtchunk.DwChannelMask = 0
		r.fmtchunk.SubFormat = [16]byte{}
	} else if fmt.Cksize != 40 {
		// Only allowed sizes for fmt chunk are 16, 18 and 40 bytes.
		return nil, ErrMalformed
	}

	// Skip fmt chunk correctly.
	_, err = rs.Seek(pre+int64(fmt.Cksize), io.SeekStart)
	if err != nil {
		return nil, err
	}
	// Validate format.
	wavfmt := Format(r.fmtchunk.WFormatTag)
	if !(wavfmt == FormatPCM || wavfmt == FormatFloat ||
		wavfmt == FormatALaw || wavfmt == FormatMuLaw) {
		return nil, ErrUnsupportedFormat
	}
	if wavfmt == FormatFloat {
		if !(r.fmtchunk.WBitsPerSample == 32 || r.fmtchunk.WBitsPerSample == 64) {
			return nil, ErrMalformed
		}
	}
	if wavfmt == FormatALaw || wavfmt == FormatMuLaw {
		if r.fmtchunk.WBitsPerSample != 8 {
			return nil, ErrMalformed
		}
	}
	r.bytespersa = int(r.fmtchunk.WBitsPerSample >> 3)
	if r.fmtchunk.WBitsPerSample&7 > 0 {
		r.bytespersa++
	}

	for {
		var data riffHeader
		err = binary.Read(rs, binary.LittleEndian, &data)
		if err != nil {
			if err == io.EOF {
				break
			}
			return nil, err
		}
		seek, err := rs.Seek(0, io.SeekCurrent)
		if err != nil {
			return nil, err
		}

		q := Section{
			Seek:   seek,
			FourCC: data.Fourcc,
			Size:   data.Cksize,
		}
		r.Headermap = append(r.Headermap, q)
		if string(data.Fourcc[:]) == `data` {
			r.data = q
		}

		_, err = rs.Seek(int64(data.Cksize), io.SeekCurrent)
		if err != nil {
			if r.data.Seek != 0 && err == io.EOF {
				// Malformed, but workable.
				break
			} else {
				return nil, err
			}
		}
	}

	_, err = rs.Seek(r.data.Seek, io.SeekStart)
	if err != nil {
		return nil, err
	}

	r.knife = make([][]float64, r.fmtchunk.NChannels)
	r.seekbuf = make([][]float64, r.fmtchunk.NChannels)

	return &r, nil
}

// Rewind seeks the file to the start of sample data.
//
// If you need the seek index itself, search for `data` section in r.Headermap.
func (r *Decoder) Rewind() (err error) {
	_, err = r.rs.Seek(r.data.Seek, io.SeekStart)
	return
}

var _ dspio.SignalReader = &Decoder{}

// NchRead returns the number of channels in a WAV file.
func (r *Decoder) NchRead() int {
	return int(r.fmtchunk.NChannels)
}

// SignalRead reads a non-overlapping multichannel grain of size len(buf[0]) from the input.
func (r *Decoder) SignalRead(prr error, buf [][]float64) (n int, err error) {
	blen := len(buf[0]) * int(r.fmtchunk.NBlockAlign)
	if cap(r.readbuf) < blen {
		r.readbuf = make([]byte, blen)
	}
	r.readbuf = r.readbuf[:blen]

	nbs, err := r.rs.Read(r.readbuf)
	n = nbs / int(r.fmtchunk.NBlockAlign)
	if err != nil {
		return n, err
	}

	switch r.fmtchunk.WFormatTag {
	case FormatALaw:
		decodeCompanded(r, r.readbuf, buf, false)
	case FormatMuLaw:
		decodeCompanded(r, r.readbuf, buf, true)
	case FormatPCM:
		decodeInteger(r, int(r.fmtchunk.WBitsPerSample), r.readbuf, buf)
	case FormatFloat:
		switch r.fmtchunk.WBitsPerSample {
		case 32:
			decodeFloat32(r, r.readbuf, buf)
		case 64:
			decodeFloat64(r, r.readbuf, buf)
		default:
			panic(`fatal: early WAV file format verification failed`)
		}
	}
	return n, nil
}

var _ dspio.GrainSeeker = &Decoder{}

// GrainSeek reads a grain of given size from file at specified left-aligned offset in samples.
//
// If len(buf) is 0, GrainSeek sets the seek position in a file so sample with index 0 of next SignalRead
// will be at offset.
//
// TODO: Internal buffering.
func (r *Decoder) GrainSeek(prr error, offset int64, buf [][]float64) error {
	size := len(buf[0])
	if offset < 0 && -offset > int64(size) {
		return io.ErrNoProgress
	}
	byteseek := max(0, offset) * int64(r.fmtchunk.NBlockAlign)
	if byteseek > int64(r.data.Size)+int64(size) {
		return io.EOF
	}
	_, err := r.rs.Seek(r.data.Seek+byteseek, io.SeekStart)
	if err != nil {
		return err
	}
	for ch := range buf {
		clear(buf[ch])
		r.knife[ch] = buf[ch][max(0, -offset):]
	}
	_, err = r.SignalRead(err, r.knife)
	if err != nil {
		return err
	}
	for ch := range buf {
		r.knife[ch] = nil
	}

	return err
}

func decodeCompanded(r *Decoder, bbuf []byte, buf [][]float64, ulaw bool) {
	nch := int(r.fmtchunk.NChannels)
	for i := range buf[0] {
		for ch := range nch {
			sa := bbuf[(i*nch+ch)*int(r.fmtchunk.NBlockAlign)/r.bytespersa:][0]
			if ulaw {
				buf[ch][i] = float64(μlaw2lpcm[sa]) / float64(1<<15)
			} else {
				buf[ch][i] = float64(alaw2lpcm[sa]) / float64(1<<15)
			}
		}
	}
}

func decodeInteger(r *Decoder, nbits int, bbuf []byte, buf [][]float64) {
	nch := int(r.fmtchunk.NChannels)
	s := [8]byte{}
	for i := range buf[0] {
		for ch := range nch {
			clear(s[:])
			copy(s[:], bbuf[(i*nch+ch)*int(r.fmtchunk.NBlockAlign)/nch:])
			sa := binary.LittleEndian.Uint64(s[:])
			sa += 1 << (nbits - 1)
			sa &= uint64(1<<nbits - 1)
			buf[ch][i] = float64(sa)/float64(int(1)<<(nbits-1)) - 1
		}
	}
}

func decodeFloat32(r *Decoder, bbuf []byte, buf [][]float64) {
	nch := int(r.fmtchunk.NChannels)
	for i := range buf[0] {
		for ch := range nch {
			s := bbuf[(i*nch+ch)*int(r.fmtchunk.NBlockAlign)/nch:]
			u := binary.LittleEndian.Uint32(s)
			buf[ch][i] = float64(math.Float32frombits(u))
		}
	}
}

func decodeFloat64(r *Decoder, bbuf []byte, buf [][]float64) {
	nch := int(r.fmtchunk.NChannels)
	for i := range buf[0] {
		for ch := range nch {
			s := bbuf[(i*nch+ch)*int(r.fmtchunk.NBlockAlign)/nch:]
			u := binary.LittleEndian.Uint64(s)
			buf[ch][i] = math.Float64frombits(u)
		}
	}
}

// InfoChunk reads the INFO chunk from the file if there is one.
// If chunk is not found, data is nil.
//
// InfoChunk assumes that there is none or only one INFO chunk in a file,
// but could be many chunks with the same tag inside of it.
// In this case, it joins all of the chunks with a line break into resulting string.
//
// If finished without error, it automatically rewinds r after reading the chunk.
//
// More advanced user might consider reading ID3 tags from files.
// Those can be read manually using chunk pointer information in r.Headermap.
func (r *Decoder) InfoChunk() (data map[[4]byte]string, err error) {
	siz := int64(0)
	for _, m := range r.Headermap {
		siz = int64(m.Size)
		if string(m.FourCC[:]) == `LIST` {
			_, err := r.rs.Seek(m.Seek, io.SeekStart)
			if err != nil {
				return nil, err
			}

			var sub [4]byte
			err = binary.Read(r.rs, binary.LittleEndian, &sub)
			if err != nil {
				return nil, err
			}
			if string(sub[:]) == `INFO` {
				goto found
			}
		}
	}
	return nil, r.Rewind()

found:
	data = make(map[[4]byte]string)
	for c := int64(siz) - 4; c > 0; {
		var head riffHeader
		err := binary.Read(r.rs, binary.LittleEndian, &head)
		if err != nil {
			return nil, err
		}
		c -= 8
		str := make([]byte, even(head.Cksize))
		_, err = r.rs.Read(str)
		if err != nil {
			return nil, err
		}
		if _, ok := data[head.Fourcc]; ok {
			data[head.Fourcc] += "\n" + string(str[:head.Cksize])
		} else {
			data[head.Fourcc] = string(str[:head.Cksize])
		}
		c -= int64(even(head.Cksize))
	}

	return data, r.Rewind()
}

func even[T constraints.Integer](x T) T {
	return x + x%2
}
