use std::io::{self, Write};

use crate::{container::compression_header::preservation_map::TagSets, io::writer::Record};

use super::write_array;

pub(super) fn write_tag_sets<W>(writer: &mut W, tag_sets: &TagSets) -> io::Result<()>
where
    W: Write,
{
    let buf = encode(tag_sets);
    write_array(writer, &buf)
}

fn encode(tag_sets: &TagSets) -> Vec<u8> {
    use noodles_bam::record::codec::encoder::data::field::ty;

    const NUL: u8 = 0x00;

    let mut buf = Vec::new();

    for keys in tag_sets.iter() {
        for key in keys {
            let tag = key.tag();
            buf.extend(tag.as_ref());
            buf.push(ty::encode(key.ty()));
        }

        buf.push(NUL);
    }

    buf
}

pub(super) fn build_tag_sets(records: &mut [Record]) -> TagSets {
    use crate::container::compression_header::preservation_map::tag_sets::Key;

    let mut tag_sets: TagSets = Vec::new();

    for record in records {
        let tag_set_id = tag_sets.iter().position(|set| {
            set.len() == record.data.len()
                && set
                    .iter()
                    .zip(&record.data)
                    .all(|(key, (tag, value))| *key == Key::new(*tag, value.ty()))
        });

        record.tag_set_id = match tag_set_id {
            Some(id) => id,
            None => {
                let id = tag_sets.len();

                let set = record
                    .data
                    .iter()
                    .map(|(tag, value)| Key::new(*tag, value.ty()))
                    .collect();

                tag_sets.push(set);

                id
            }
        };
    }

    tag_sets
}

#[cfg(test)]
mod tests {
    use noodles_sam::alignment::record::data::field::{Tag, Type};

    use super::*;
    use crate::container::compression_header::preservation_map::tag_sets::Key;

    #[test]
    fn test_write_tag_sets() -> io::Result<()> {
        let mut buf = Vec::new();

        let tag_sets = vec![
            vec![Key::new(Tag::ALIGNMENT_HIT_COUNT, Type::Int8)],
            vec![
                Key::new(Tag::ALIGNMENT_HIT_COUNT, Type::Int8),
                Key::new(Tag::COMMENT, Type::String),
            ],
        ];

        write_tag_sets(&mut buf, &tag_sets)?;

        let expected = [
            0x0b, // data_len
            0x4e, 0x48, 0x63, // NH:c
            0x00, // nul
            0x4e, 0x48, 0x63, // NH:c
            0x43, 0x4f, 0x5a, // CO:Z
            0x00, // nul
        ];

        assert_eq!(buf, expected);

        Ok(())
    }

    #[test]
    fn test_build_tag_sets() {
        use noodles_sam::alignment::record_buf::data::field::Value;

        let mut records = [
            Record::default(),
            Record {
                data: vec![(Tag::ALIGNMENT_HIT_COUNT, Value::Int8(1))],
                ..Default::default()
            },
            Record {
                data: vec![(Tag::ALIGNMENT_HIT_COUNT, Value::Int8(2))],
                ..Default::default()
            },
            Record {
                data: vec![
                    (Tag::ALIGNMENT_HIT_COUNT, Value::Int8(1)),
                    (Tag::COMMENT, Value::from("ndls")),
                ],
                ..Default::default()
            },
        ];

        let actual = build_tag_sets(&mut records);

        let expected = vec![
            vec![],
            vec![Key::new(Tag::ALIGNMENT_HIT_COUNT, Type::Int8)],
            vec![
                Key::new(Tag::ALIGNMENT_HIT_COUNT, Type::Int8),
                Key::new(Tag::COMMENT, Type::String),
            ],
        ];

        assert_eq!(actual, expected);

        assert_eq!(records[0].tag_set_id, 0);
        assert_eq!(records[1].tag_set_id, 1);
        assert_eq!(records[2].tag_set_id, 1);
        assert_eq!(records[3].tag_set_id, 2);
    }
}
