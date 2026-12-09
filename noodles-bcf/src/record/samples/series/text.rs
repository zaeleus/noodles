use std::io::Write;

use memchr::memchr;
use noodles_vcf::{
    self as vcf,
    header::{
        FileFormat,
        record::value::map::format::{self, Number},
    },
    variant::record::samples::keys::key,
};

use super::Series;
use crate::record::{
    codec::value::{Float, Int8, Int16, Int32},
    value::Type,
};

const VCF_4_4: FileFormat = FileFormat::new(4, 4);

const MISSING: u8 = b'.';

#[derive(Clone, Copy)]
enum Kind {
    Genotype,
    Integer,
    IntegerArray,
    Float,
    FloatArray,
    String,
}

enum Integer {
    Value(i32),
    Missing,
    EndOfVector,
    Invalid,
}

/// Writes the samples as VCF text, each preceded by a tab.
///
/// This returns `false` for anything that is not an integer, float or genotype (GT) value, and
/// for any value that is invalid. The caller then discards `dst` and uses the generic path, which
/// keeps its errors.
pub(crate) fn write_text(
    series: &[Series<'_>],
    sample_count: usize,
    header: &vcf::Header,
    dst: &mut Vec<u8>,
) -> bool {
    let Some(kinds) = series
        .iter()
        .map(|s| kind(s, header))
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };

    if kinds.is_empty() {
        return false;
    }

    let file_format = header.file_format();

    for i in 0..sample_count {
        dst.push(b'\t');

        for (j, (s, kind)) in series.iter().zip(&kinds).enumerate() {
            if j > 0 {
                dst.push(b':');
            }

            let Some(src) = value_src(s, i) else {
                return false;
            };

            let is_written = match kind {
                Kind::Genotype => write_genotype(dst, file_format, src, element_size(s.ty)),
                Kind::Integer => match integer(src) {
                    Integer::Value(n) => {
                        write_integer(dst, n);
                        true
                    }
                    Integer::Missing => {
                        dst.push(MISSING);
                        true
                    }
                    Integer::EndOfVector | Integer::Invalid => false,
                },
                Kind::IntegerArray => write_integer_array(dst, src, element_size(s.ty)),
                Kind::Float => match float(src) {
                    Float::Value(n) => write!(dst, "{n}").is_ok(),
                    Float::Missing => {
                        dst.push(MISSING);
                        true
                    }
                    _ => false,
                },
                Kind::FloatArray => write_float_array(dst, src),
                Kind::String => write_string(dst, src),
            };

            if !is_written {
                return false;
            }
        }
    }

    true
}

// This mirrors the dispatch in `Series::get`. Every case that does not give an integer, float or
// genotype value goes to the generic path.
fn kind(series: &Series<'_>, header: &vcf::Header) -> Option<Kind> {
    let name = series.name(header).ok()?;

    if name == key::GENOTYPE {
        return matches!(series.ty, Type::Int8(_) | Type::Int16(_) | Type::Int32(_))
            .then_some(Kind::Genotype);
    }

    let format = header.formats().get(name)?;

    match (format.number(), format.ty(), series.ty) {
        (Number::Count(0), _, _) => None,
        (_, _, Type::Int8(0) | Type::Int16(0) | Type::Int32(0) | Type::Float(0)) => None,
        (
            Number::Count(1),
            format::Type::Integer,
            Type::Int8(1) | Type::Int16(1) | Type::Int32(1),
        ) => Some(Kind::Integer),
        (Number::Count(1), format::Type::Float, Type::Float(1)) => Some(Kind::Float),
        (Number::Count(1), format::Type::String, Type::String(len)) if len > 0 => {
            Some(Kind::String)
        }
        (Number::Count(1), _, _) => None,
        (_, format::Type::Integer, Type::Int8(_) | Type::Int16(_) | Type::Int32(_)) => {
            Some(Kind::IntegerArray)
        }
        (_, format::Type::Float, Type::Float(_)) => Some(Kind::FloatArray),
        _ => None,
    }
}

fn element_size(ty: Type) -> usize {
    match ty {
        Type::Int8(_) | Type::String(_) => 1,
        Type::Int16(_) => 2,
        Type::Int32(_) | Type::Float(_) => 4,
    }
}

fn value_src<'r>(series: &Series<'r>, i: usize) -> Option<&'r [u8]> {
    let len = match series.ty {
        Type::Int8(n) | Type::Int16(n) | Type::Int32(n) | Type::Float(n) | Type::String(n) => n,
    };

    let size = element_size(series.ty) * len;
    let start = size.checked_mul(i)?;
    let end = start.checked_add(size)?;
    series.src.get(start..end)
}

fn integer(src: &[u8]) -> Integer {
    match *src {
        [a] => match Int8::from(a as i8) {
            Int8::Value(n) => Integer::Value(i32::from(n)),
            Int8::Missing => Integer::Missing,
            Int8::EndOfVector => Integer::EndOfVector,
            Int8::Reserved(_) => Integer::Invalid,
        },
        [a, b] => match Int16::from(i16::from_le_bytes([a, b])) {
            Int16::Value(n) => Integer::Value(i32::from(n)),
            Int16::Missing => Integer::Missing,
            Int16::EndOfVector => Integer::EndOfVector,
            Int16::Reserved(_) => Integer::Invalid,
        },
        [a, b, c, d] => match Int32::from(i32::from_le_bytes([a, b, c, d])) {
            Int32::Value(n) => Integer::Value(n),
            Int32::Missing => Integer::Missing,
            Int32::EndOfVector => Integer::EndOfVector,
            Int32::Reserved(_) => Integer::Invalid,
        },
        _ => Integer::Invalid,
    }
}

fn float(src: &[u8]) -> Float {
    match *src {
        [a, b, c, d] => Float::from(f32::from_le_bytes([a, b, c, d])),
        _ => Float::Reserved(f32::NAN),
    }
}

fn write_integer_array(dst: &mut Vec<u8>, src: &[u8], size: usize) -> bool {
    let mut values = src.chunks_exact(size).map(integer);

    match (values.next(), values.next()) {
        (Some(Integer::Missing), None | Some(Integer::EndOfVector)) => {
            dst.push(MISSING);
            return true;
        }
        (None | Some(Integer::EndOfVector), _) => return false,
        _ => {}
    }

    for (i, value) in src.chunks_exact(size).map(integer).enumerate() {
        if i > 0 && !matches!(value, Integer::EndOfVector) {
            dst.push(b',');
        }

        match value {
            Integer::Value(n) => write_integer(dst, n),
            Integer::Missing => dst.push(MISSING),
            Integer::EndOfVector => break,
            Integer::Invalid => return false,
        }
    }

    true
}

fn write_float_array(dst: &mut Vec<u8>, src: &[u8]) -> bool {
    const SIZE: usize = 4;

    let mut values = src.as_chunks::<SIZE>().0.iter().map(|c| float(c));

    match (values.next(), values.next()) {
        (Some(Float::Missing), None | Some(Float::EndOfVector)) => {
            dst.push(MISSING);
            return true;
        }
        (None | Some(Float::EndOfVector), _) => return false,
        _ => {}
    }

    for (i, value) in src
        .as_chunks::<SIZE>()
        .0
        .iter()
        .map(|c| float(c))
        .enumerate()
    {
        if i > 0 && !matches!(value, Float::EndOfVector) {
            dst.push(b',');
        }

        match value {
            Float::Value(n) => {
                if write!(dst, "{n}").is_err() {
                    return false;
                }
            }
            Float::Missing => dst.push(MISSING),
            Float::EndOfVector => break,
            Float::Reserved(_) => return false,
        }
    }

    true
}

// This mirrors `Genotype::iter` and the VCF writer's `write_genotype`.
fn write_genotype(dst: &mut Vec<u8>, file_format: FileFormat, src: &[u8], size: usize) -> bool {
    const PHASED: u8 = b'|';
    const UNPHASED: u8 = b'/';

    let mut first = None;
    let mut is_rest_unphased = false;

    for (i, value) in src.chunks_exact(size).map(integer).enumerate() {
        match value {
            Integer::Value(n) if n >= 0 => {
                if i == 0 {
                    first = Some(n);
                } else if n & 0x01 == 0 {
                    is_rest_unphased = true;
                }
            }
            Integer::EndOfVector => break,
            _ => return false,
        }
    }

    let Some(first) = first else {
        return false;
    };

    if file_format >= VCF_4_4 {
        let is_first_phased = first & 0x01 == 1;

        // The writer writes the first phasing only when it differs from the implicit phasing.
        if is_first_phased == is_rest_unphased {
            dst.push(if is_first_phased { PHASED } else { UNPHASED });
        }
    }

    for (i, value) in src.chunks_exact(size).map(integer).enumerate() {
        let Integer::Value(n) = value else {
            break;
        };

        if i > 0 {
            dst.push(if n & 0x01 == 1 { PHASED } else { UNPHASED });
        }

        match n >> 1 {
            0 => dst.push(MISSING),
            m => write_integer(dst, m - 1),
        }
    }

    true
}

fn write_integer(dst: &mut Vec<u8>, n: i32) {
    let mut buf = [0; 11];
    let mut i = buf.len();
    let mut m = n.unsigned_abs();

    loop {
        i -= 1;
        buf[i] = b'0' + (m % 10) as u8;
        m /= 10;

        if m == 0 {
            break;
        }
    }

    if n < 0 {
        i -= 1;
        buf[i] = b'-';
    }

    dst.extend_from_slice(&buf[i..]);
}

// This mirrors `get_string_value` and the VCF writer's `write_string`. Strings that need percent
// encoding go to the generic path.
fn write_string(dst: &mut Vec<u8>, src: &[u8]) -> bool {
    const NUL: u8 = 0x00;

    let s = match memchr(NUL, src) {
        Some(i) => &src[..i],
        None => src,
    };

    let is_plain = |b: &u8| matches!(b, b' '..=b'~') && !matches!(b, b':' | b'%' | b',');

    if s.is_empty() || !s.iter().all(is_plain) {
        false
    } else {
        dst.extend_from_slice(s);
        true
    }
}

#[cfg(test)]
mod tests {
    use std::io;

    use noodles_vcf::variant::record::{
        AlternateBases, Filters, Ids, Info, ReferenceBases, Samples, samples,
    };

    use super::*;
    use crate::Record;

    // Takes the generic path: every required method is forwarded, but not `write_text`.
    struct GenericSamples<'r>(Box<dyn Samples + 'r>);

    impl Samples for GenericSamples<'_> {
        fn is_empty(&self) -> bool {
            self.0.is_empty()
        }

        fn len(&self) -> usize {
            self.0.len()
        }

        fn column_names<'a, 'h: 'a>(
            &'a self,
            header: &'h vcf::Header,
        ) -> Box<dyn Iterator<Item = io::Result<&'a str>> + 'a> {
            self.0.column_names(header)
        }

        fn select<'a, 'h: 'a>(
            &'a self,
            header: &'h vcf::Header,
            column_name: &str,
        ) -> Option<io::Result<Box<dyn samples::Series + 'a>>> {
            self.0.select(header, column_name)
        }

        fn series(
            &self,
        ) -> Box<dyn Iterator<Item = io::Result<Box<dyn samples::Series + '_>>> + '_> {
            self.0.series()
        }

        fn iter(&self) -> Box<dyn Iterator<Item = Box<dyn samples::Sample + '_>> + '_> {
            self.0.iter()
        }
    }

    struct GenericRecord<'r>(&'r Record);

    impl vcf::variant::Record for GenericRecord<'_> {
        fn reference_sequence_name<'a, 'h: 'a>(
            &'a self,
            header: &'h vcf::Header,
        ) -> io::Result<&'a str> {
            vcf::variant::Record::reference_sequence_name(self.0, header)
        }

        fn variant_start(&self) -> Option<io::Result<noodles_core::Position>> {
            vcf::variant::Record::variant_start(self.0)
        }

        fn ids(&self) -> Box<dyn Ids + '_> {
            vcf::variant::Record::ids(self.0)
        }

        fn reference_bases(&self) -> Box<dyn ReferenceBases + '_> {
            vcf::variant::Record::reference_bases(self.0)
        }

        fn alternate_bases(&self) -> Box<dyn AlternateBases + '_> {
            vcf::variant::Record::alternate_bases(self.0)
        }

        fn quality_score(&self) -> Option<io::Result<f32>> {
            vcf::variant::Record::quality_score(self.0)
        }

        fn filters(&self) -> Box<dyn Filters + '_> {
            vcf::variant::Record::filters(self.0)
        }

        fn info(&self) -> Box<dyn Info + '_> {
            vcf::variant::Record::info(self.0)
        }

        fn samples(&self) -> io::Result<Box<dyn Samples + '_>> {
            vcf::variant::Record::samples(self.0)
                .map(|samples| Box::new(GenericSamples(samples)) as Box<dyn Samples>)
        }
    }

    fn write(header: &vcf::Header, record: &dyn vcf::variant::Record) -> io::Result<Vec<u8>> {
        use vcf::variant::io::Write;

        let mut writer = vcf::io::Writer::new(Vec::new());
        writer.write_variant_record(header, record)?;
        Ok(writer.into_inner())
    }

    fn t(file_format: &str, samples: &[&str]) -> io::Result<Vec<bool>> {
        use vcf::variant::io::Write;

        let src = format!(
            "##fileformat={file_format}
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"\">
##FORMAT=<ID=XI,Number=.,Type=Integer,Description=\"\">
##FORMAT=<ID=XF,Number=1,Type=Float,Description=\"\">
##FORMAT=<ID=XA,Number=.,Type=Float,Description=\"\">
##FORMAT=<ID=XS,Number=1,Type=String,Description=\"\">
##contig=<ID=sq0>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
{}",
            samples
                .iter()
                .map(|sample| format!("sq0\t1\t.\tA\tC\t.\t.\t.\tGT:GQ:XI:XF:XA:XS\t{sample}\n"))
                .collect::<String>()
        );

        let mut reader = vcf::io::Reader::new(src.as_bytes());
        let header = reader.read_header()?;

        let mut writer = crate::io::Writer::new(Vec::new());
        writer.write_header(&header)?;

        for result in reader.record_bufs(&header) {
            let record = result?;
            writer.write_variant_record(&header, &record)?;
        }

        let buf = writer.into_inner().finish()?;

        let mut reader = crate::io::Reader::new(&buf[..]);
        let header = reader.read_header()?;

        let mut is_direct = Vec::new();

        for result in reader.records() {
            let record = result?;
            let expected = write(&header, &GenericRecord(&record))?;
            let actual = write(&header, &record)?;
            assert_eq!(
                String::from_utf8_lossy(&actual),
                String::from_utf8_lossy(&expected)
            );
            let mut buf = Vec::new();
            is_direct.push(vcf::variant::Record::samples(&record)?.write_text(&header, &mut buf));
        }

        assert_eq!(is_direct.len(), samples.len());

        Ok(is_direct)
    }

    #[test]
    fn test_write_text() -> io::Result<()> {
        let common = [
            "0/1:3:1,2:0.5:1.5,.:a",
            "./.:.:.:.:.:.",
            "1|1:120:30000,.:NaN:.,2:x_y",
            "0:.:5:1e-3:3:.",
            "70/71:-5:100000,-1:-0.0:1e10,inf:x%3Ay",
            "0|1/2:1:.,.:1.25:.,.:b",
            ".|.:1:1:1:1:.",
        ];

        let mut expected = vec![true, true, true, true, false, true, true];
        assert_eq!(t("VCFv4.3", &common)?, expected);

        let mut samples = common.to_vec();
        samples.extend([
            "|0/1:1:1:1:1:c",
            "/0|1:1:1:1:1:c",
            "/1:1:1:1:1:c",
            "|1:1:1:1:1:c",
        ]);
        expected.extend([true; 4]);
        assert_eq!(t("VCFv4.4", &samples)?, expected);

        Ok(())
    }

    #[test]
    fn test_write_integer() {
        for n in [0, 7, -7, 10, 99, -100, i32::MAX, i32::MIN + 8] {
            let mut dst = Vec::new();
            write_integer(&mut dst, n);
            assert_eq!(dst, n.to_string().into_bytes());
        }
    }
}
