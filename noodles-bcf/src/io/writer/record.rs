use std::io;

use noodles_vcf::{self as vcf, header::StringMaps, variant::Record};

use super::num::write_u32_le;
use crate::record::codec::encoder::{samples::SampleBufs, site::InfoKeyCache};

/// Appends a record to `dst`, using `info_keys` and `sample_bufs` as scratch.
pub fn write_record<R>(
    dst: &mut Vec<u8>,
    info_keys: &mut InfoKeyCache,
    sample_bufs: &mut SampleBufs,
    header: &vcf::Header,
    string_maps: &StringMaps,
    record: &R,
) -> io::Result<()>
where
    R: Record + ?Sized,
{
    use crate::record::codec::encoder::{samples::write_samples, site::write_site};

    // l_shared and l_indiv are set once the site and samples are written.
    let lengths_start = dst.len();
    dst.extend_from_slice(&[0; 8]);

    let site_start = dst.len();
    write_site(dst, header, string_maps, record, info_keys)?;
    let samples_start = dst.len();

    let samples = record.samples()?;

    if !samples.is_empty() {
        write_samples(dst, sample_bufs, header, string_maps, samples)?;
    };

    let l_shared = u32::try_from(samples_start - site_start)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    let l_indiv = u32::try_from(dst.len() - samples_start)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    let mut lengths = &mut dst[lengths_start..site_start];
    write_u32_le(&mut lengths, l_shared)?;
    write_u32_le(&mut lengths, l_indiv)?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_record() -> Result<(), Box<dyn std::error::Error>> {
        use noodles_core::Position;
        use vcf::header::record::value::{Map, map::Contig};

        let header = vcf::Header::builder()
            .add_contig("sq0", Map::<Contig>::new())
            .build();

        let string_maps = StringMaps::try_from(&header)?;

        let record = vcf::variant::RecordBuf::builder()
            .set_reference_sequence_name("sq0")
            .set_variant_start(Position::MIN)
            .set_reference_bases("A")
            .build();

        let mut buf = Vec::new();
        write_record(
            &mut buf,
            &mut InfoKeyCache::default(),
            &mut SampleBufs::default(),
            &header,
            &string_maps,
            &record,
        )?;

        let expected = [
            0x1c, 0x00, 0x00, 0x00, // l_shared = 28
            0x00, 0x00, 0x00, 0x00, // l_indiv = 0
            0x00, 0x00, 0x00, 0x00, // chrom = 0,
            0x00, 0x00, 0x00, 0x00, // pos = 0 (0-based)
            0x01, 0x00, 0x00, 0x00, // rlen = 1
            0x01, 0x00, 0x80, 0x7f, // qual = Float::Missing
            0x00, 0x00, // n_info = 0
            0x01, 0x00, // n_allele = 1
            0x00, // n_fmt = 0
            0x00, 0x00, 0x00, // n_sample = 0
            0x07, // id = None
            0x17, b'A', // ref = A, alt = []
            0x00, // filter = []
        ];

        assert_eq!(buf, expected);

        Ok(())
    }

    mod generic {
        use std::io;

        use noodles_vcf::{
            self as vcf,
            variant::record::{
                AlternateBases, Filters, Ids, Info, ReferenceBases, Samples, info, samples,
            },
        };

        // Takes the generic paths: every required method is forwarded, but not `as_text`.
        pub(super) struct GenericInfo<'r>(Box<dyn Info + 'r>);

        impl Info for GenericInfo<'_> {
            fn is_empty(&self) -> bool {
                self.0.is_empty()
            }

            fn len(&self) -> usize {
                self.0.len()
            }

            fn get<'a, 'h: 'a>(
                &'a self,
                header: &'h vcf::Header,
                key: &str,
            ) -> Option<io::Result<Option<info::field::Value<'a>>>> {
                self.0.get(header, key)
            }

            fn iter<'a, 'h: 'a>(
                &'a self,
                header: &'h vcf::Header,
            ) -> Box<dyn Iterator<Item = io::Result<(&'a str, Option<info::field::Value<'a>>)>> + 'a>
            {
                self.0.iter(header)
            }
        }

        pub(super) struct GenericSamples<'r>(Box<dyn Samples + 'r>);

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
            ) -> Box<dyn Iterator<Item = io::Result<Box<dyn samples::Series + '_>>> + '_>
            {
                self.0.series()
            }

            fn iter(&self) -> Box<dyn Iterator<Item = Box<dyn samples::Sample + '_>> + '_> {
                self.0.iter()
            }
        }

        pub(super) struct GenericRecord<'r>(pub(super) &'r vcf::Record);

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
                Box::new(GenericInfo(vcf::variant::Record::info(self.0)))
            }

            fn samples(&self) -> io::Result<Box<dyn Samples + '_>> {
                vcf::variant::Record::samples(self.0)
                    .map(|samples| Box::new(GenericSamples(samples)) as Box<dyn Samples>)
            }
        }
    }

    #[test]
    fn test_write_record_from_text_matches_generic() -> Result<(), Box<dyn std::error::Error>> {
        use self::generic::GenericRecord;

        let header: vcf::Header = "\
##fileformat=VCFv4.5
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"\">
##INFO=<ID=IA,Number=.,Type=Integer,Description=\"\">
##INFO=<ID=FL,Number=0,Type=Flag,Description=\"\">
##INFO=<ID=ST,Number=1,Type=String,Description=\"\">
##INFO=<ID=CS,Number=1,Type=Character,Description=\"\">
##INFO=<ID=Z0,Number=0,Type=Integer,Description=\"\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"\">
##FORMAT=<ID=AB,Number=1,Type=Float,Description=\"\">
##FORMAT=<ID=FA,Number=.,Type=Float,Description=\"\">
##FORMAT=<ID=ST,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=SA,Number=2,Type=String,Description=\"\">
##FORMAT=<ID=CH,Number=1,Type=Character,Description=\"\">
##FORMAT=<ID=Z0,Number=0,Type=Integer,Description=\"\">
##contig=<ID=sq0>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2
"
        .parse()?;

        let string_maps = StringMaps::try_from(&header)?;

        let infos = [
            ".",
            "DP=10;AF=0.5,0.25;AC=1,2;FL;ST=abc",
            "AC=1,2;DP=3",
            "ST=x;DP=3;AC=1,2;IA=1,.,-3",
            "AC=1,x",
            "AC=1,,2",
            "AC=.",
            "AC=",
            "AC=-2147483648",
            "AC=-200,70000",
            "AF=0.5,nan",
            "AF=inf,1e3",
            "AF=0.5,x",
            "DP=1.5",
            "DP=99999999999",
            "END=10",
            "END=x",
            "FL=1",
            "FL;FL",
            "ST=a%3Bb",
            "ST=a%",
            "CS=ab",
            "Z0=1",
            "UNK=1",
            "DP=1;DP=2",
            "DP=10;;AC=1",
            "DP=10;=1",
        ];

        let samples = [
            ("GT:AD:DP", "0/0:21,0:21\t0|1:3,4:7\t./.:.:."),
            ("GT:AD:DP", "0/1|2:1,,2:5\t/0:.,3:1\t1"),
            ("GT:AD:DP", ".\t0/0:\t0/0:1:2:3:4"),
            (
                "GT:AD:DP:PL",
                "0/1:1,2,3,4:5:0,10,100,1000,10000,100000\t.:.:.:.\t1/1",
            ),
            ("GT:AD", "0/0:1,x\t1/1:"),
            ("GT:AD", "0/0:99999999999\t1/1:2"),
            ("GT:AD", "0/0:-200,300\t1/1:70000"),
            ("GT", "0\t1\t."),
            ("GT:DP", "0:1\t.:2\t1|1"),
            ("GT", "0/1/2\t1|1/0\t10/2"),
            ("GT", "0/99999\t1/1\t."),
            ("GT", "0/a\t1/1\t."),
            ("GT", "0|\t1/1\t0/1/2"),
            ("GT:GT", "0/0:1/1\t0|1\t."),
            ("DP:AB:FA", "5:0.25:1.5,.\t.:.:.\t300:x:2"),
            ("DP:AB", "1:inf\t2:nan\t3:1e-3"),
            ("DP", "1.5\t2\t3"),
            ("ST:SA:CH", "a%3Ab:x,y:c\t.:.:.\t%00:.,z:%2E"),
            ("ST", "a;b\tc=d\t%"),
            ("CH", "ab\tc\td"),
            ("Z0", "1\t.\t."),
            ("GT:XX", "0/0:1\t1/1:2\t."),
            ("GT:DP", "0/0:1:2\t0/1\t."),
            ("GT:DP", ".\t.\t."),
        ];

        let mut fast_info_keys = InfoKeyCache::default();
        let mut fast_sample_bufs = SampleBufs::default();

        for info in infos {
            for (format, samples) in samples {
                let line = format!("sq0\t1\t.\tA\tC,G\t.\t.\t{info}\t{format}\t{samples}\n");
                let record = vcf::Record::try_from(line.as_bytes())?;

                let mut fast = Vec::new();
                let fast = write_record(
                    &mut fast,
                    &mut fast_info_keys,
                    &mut fast_sample_bufs,
                    &header,
                    &string_maps,
                    &record,
                )
                .map(|_| fast)
                .map_err(|e| e.kind());

                let mut generic = Vec::new();
                let generic = write_record(
                    &mut generic,
                    &mut InfoKeyCache::default(),
                    &mut SampleBufs::default(),
                    &header,
                    &string_maps,
                    &GenericRecord(&record),
                )
                .map(|_| generic)
                .map_err(|e| e.kind());

                assert_eq!(fast, generic, "{line:?}");
            }
        }

        Ok(())
    }
}
