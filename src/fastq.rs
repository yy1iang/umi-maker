use memchr::memchr;

#[derive(Debug, Clone)]
pub struct FastqRecord {
    pub header: Vec<u8>,
    pub sequence: Vec<u8>,
    pub plus: Vec<u8>,
    pub quality: Vec<u8>,
}

impl FastqRecord {
    pub fn add_umi(&self, umi_5: Option<&[u8]>, umi_3: Option<&[u8]>, umi_qual: &[u8]) -> Self {
        let mut new_sequence = Vec::with_capacity(
            self.sequence.len() + umi_5.map_or(0, |u| u.len()) + umi_3.map_or(0, |u| u.len()),
        );

        if let Some(u) = umi_5 {
            new_sequence.extend_from_slice(u);
        }
        new_sequence.extend_from_slice(&self.sequence);
        if let Some(u) = umi_3 {
            new_sequence.extend_from_slice(u);
        }

        let mut new_quality = Vec::with_capacity(
            self.quality.len()
                + umi_5.map_or(0, |_| umi_qual.len())
                + umi_3.map_or(0, |_| umi_qual.len()),
        );

        if umi_5.is_some() {
            new_quality.extend_from_slice(umi_qual);
        }
        new_quality.extend_from_slice(&self.quality);
        if umi_3.is_some() {
            new_quality.extend_from_slice(umi_qual);
        }

        FastqRecord {
            header: self.header.clone(),
            sequence: new_sequence,
            plus: self.plus.clone(),
            quality: new_quality,
        }
    }

    pub fn to_bytes(&self) -> Vec<u8> {
        let mut buf = Vec::with_capacity(
            self.header.len() + self.sequence.len() + self.plus.len() + self.quality.len() + 4,
        );
        buf.extend_from_slice(&self.header);
        buf.push(b'\n');
        buf.extend_from_slice(&self.sequence);
        buf.push(b'\n');
        buf.extend_from_slice(&self.plus);
        buf.push(b'\n');
        buf.extend_from_slice(&self.quality);
        buf.push(b'\n');
        buf
    }
}

pub struct FastqParser;

impl FastqParser {
    pub fn parse_records(data: &[u8]) -> Vec<FastqRecord> {
        let mut records = Vec::new();
        let mut pos = 0;

        while pos < data.len() {
            if data[pos] != b'@' {
                pos += 1;
                continue;
            }

            let header_end = match memchr(b'\n', &data[pos..]) {
                Some(i) => pos + i,
                None => break,
            };
            let header = data[pos..header_end].to_vec();
            pos = header_end + 1;

            let seq_end = match memchr(b'\n', &data[pos..]) {
                Some(i) => pos + i,
                None => break,
            };
            let sequence = data[pos..seq_end].to_vec();
            pos = seq_end + 1;

            let plus_end = match memchr(b'\n', &data[pos..]) {
                Some(i) => pos + i,
                None => break,
            };
            if data[pos] != b'+' {
                pos = plus_end + 1;
                continue;
            }
            let plus = data[pos..plus_end].to_vec();
            pos = plus_end + 1;

            let qual_end = match memchr(b'\n', &data[pos..]) {
                Some(i) => pos + i,
                None => break,
            };
            let quality = data[pos..qual_end].to_vec();
            pos = qual_end + 1;

            records.push(FastqRecord {
                header,
                sequence,
                plus,
                quality,
            });
        }

        records
    }
}
