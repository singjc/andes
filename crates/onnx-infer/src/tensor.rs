use std::ops::Index;

use crate::error::{Error, Result};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TensorDType {
    F32,
    I32,
    I64,
    U32,
}

#[derive(Debug, Clone, PartialEq)]
pub enum TensorData {
    F32(Vec<f32>),
    I32(Vec<i32>),
    I64(Vec<i64>),
    U32(Vec<u32>),
}

impl TensorData {
    pub fn dtype(&self) -> TensorDType {
        match self {
            Self::F32(_) => TensorDType::F32,
            Self::I32(_) => TensorDType::I32,
            Self::I64(_) => TensorDType::I64,
            Self::U32(_) => TensorDType::U32,
        }
    }

    pub fn len(&self) -> usize {
        match self {
            Self::F32(v) => v.len(),
            Self::I32(v) => v.len(),
            Self::I64(v) => v.len(),
            Self::U32(v) => v.len(),
        }
    }

    pub fn iter(&self) -> std::slice::Iter<'_, f32> {
        match self {
            Self::F32(v) => v.iter(),
            _ => panic!("typed tensor is not f32"),
        }
    }

    pub fn as_f32(&self) -> Option<&[f32]> {
        match self {
            Self::F32(v) => Some(v),
            _ => None,
        }
    }

    pub fn to_f32(&self) -> Vec<f32> {
        match self {
            Self::F32(v) => v.clone(),
            Self::I32(v) => v.iter().map(|&x| x as f32).collect(),
            Self::I64(v) => v.iter().map(|&x| x as f32).collect(),
            Self::U32(v) => v.iter().map(|&x| x as f32).collect(),
        }
    }
}

impl Index<usize> for TensorData {
    type Output = f32;

    fn index(&self, index: usize) -> &Self::Output {
        match self {
            Self::F32(v) => &v[index],
            _ => panic!("typed tensor is not f32"),
        }
    }
}

impl PartialEq<Vec<f32>> for TensorData {
    fn eq(&self, other: &Vec<f32>) -> bool {
        matches!(self, Self::F32(data) if data == other)
    }
}

impl From<Vec<f32>> for TensorData {
    fn from(data: Vec<f32>) -> Self {
        Self::F32(data)
    }
}

impl From<Vec<i32>> for TensorData {
    fn from(data: Vec<i32>) -> Self {
        Self::I32(data)
    }
}

impl From<Vec<i64>> for TensorData {
    fn from(data: Vec<i64>) -> Self {
        Self::I64(data)
    }
}

impl From<Vec<u32>> for TensorData {
    fn from(data: Vec<u32>) -> Self {
        Self::U32(data)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct NamedTensor {
    pub name: String,
    pub shape: Vec<usize>,
    pub data: TensorData,
}

impl NamedTensor {
    pub fn new<T: Into<TensorData>>(
        name: impl Into<String>,
        shape: Vec<usize>,
        data: T,
    ) -> Result<Self> {
        let name = name.into();
        let data = data.into();
        let expected = element_count(&shape).ok_or_else(|| {
            Error::InvalidArg(format!("tensor `{name}`: shape {shape:?} overflows usize"))
        })?;
        if data.len() != expected {
            return Err(Error::ShapeMismatch {
                name,
                got: shape,
                got_nelem: data.len(),
                expected_nelem: expected,
            });
        }
        Ok(Self { name, shape, data })
    }

    pub fn dtype(&self) -> TensorDType {
        self.data.dtype()
    }

    pub fn len(&self) -> usize {
        self.data.len()
    }

    pub fn is_empty(&self) -> bool {
        self.data.len() == 0
    }

    pub fn batch_size(&self) -> usize {
        self.shape.first().copied().unwrap_or(1)
    }

    pub fn rows(&self) -> Result<Vec<NamedTensor>> {
        if self.shape.is_empty() {
            return Ok(vec![self.clone()]);
        }
        let batch = self.shape[0];
        if batch == 0 {
            return Ok(Vec::new());
        }
        let row_nelem = self.data.len() / batch;
        let row_shape: Vec<usize> = if self.shape.len() == 1 {
            vec![1]
        } else {
            self.shape[1..].to_vec()
        };
        let mut out = Vec::with_capacity(batch);
        for i in 0..batch {
            let start = i * row_nelem;
            let end = start + row_nelem;
            let row_data = match &self.data {
                TensorData::F32(v) => TensorData::F32(v[start..end].to_vec()),
                TensorData::I32(v) => TensorData::I32(v[start..end].to_vec()),
                TensorData::I64(v) => TensorData::I64(v[start..end].to_vec()),
                TensorData::U32(v) => TensorData::U32(v[start..end].to_vec()),
            };
            out.push(NamedTensor::new(
                format!("{}[{i}]", self.name),
                row_shape.clone(),
                row_data,
            )?);
        }
        Ok(out)
    }
}

pub fn element_count(dims: &[usize]) -> Option<usize> {
    dims.iter().try_fold(1usize, |acc, &d| acc.checked_mul(d))
}

pub(crate) fn checked_element_count(dims: &[usize], what: &str) -> Result<usize> {
    element_count(dims)
        .ok_or_else(|| Error::InvalidArg(format!("{what}: shape {dims:?} overflows usize")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preserves_integer_dtype() {
        let tensor = NamedTensor::new("residue_ids", vec![2], vec![1_i64, 2]).unwrap();
        assert_eq!(tensor.dtype(), TensorDType::I64);
        assert_eq!(tensor.data, TensorData::I64(vec![1, 2]));
    }

    #[test]
    fn rejects_overflowing_shape() {
        let err = NamedTensor::new("x", vec![usize::MAX, 2], Vec::<f32>::new()).unwrap_err();
        assert!(matches!(err, Error::InvalidArg(_)), "{err:?}");
        assert_eq!(element_count(&[]), Some(1));
        assert_eq!(element_count(&[3, 0, usize::MAX]), Some(0));
        assert_eq!(element_count(&[usize::MAX, 2]), None);
    }

    #[test]
    fn rejects_mismatched_nelem() {
        let err = NamedTensor::new("x", vec![2, 3], vec![1.0; 5]).unwrap_err();
        assert!(matches!(err, Error::ShapeMismatch { .. }));
    }

    #[test]
    fn splits_batch_rows() {
        let t = NamedTensor::new("x", vec![2, 3], vec![1., 2., 3., 4., 5., 6.]).unwrap();
        let rows = t.rows().unwrap();
        assert_eq!(rows[0].data, TensorData::F32(vec![1., 2., 3.]));
        assert_eq!(rows[1].data, TensorData::F32(vec![4., 5., 6.]));
    }
}
