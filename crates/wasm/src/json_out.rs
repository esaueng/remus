//! Compact construction of JSON object responses.
//!
//! `serde_json::json!({...})` expands every entry in place: a key
//! allocation, a generic `to_value(..).unwrap()`, the map insertion and the
//! drop of the replaced value. Repeated over the binding layer's many cold
//! response objects that code dominates their size. [`json_object!`] builds
//! the same [`Value`] with one shared out-of-line insertion per entry.
//!
//! The values are identical to `json!`'s: [`IntoJson`] converts each
//! supported type exactly as `serde_json::to_value` does, and objects are
//! `serde_json::Map`s, so key order and serialized bytes do not change. A
//! value of any other `Serialize` type is written `serde_json::json!(value)`
//! inside the object, which keeps `json!`'s own conversion.

use serde_json::{Map, Number, Value};

/// Out-of-line insertion into a JSON object, shared by every response
/// builder. Each method inserts `key` exactly as `Map::insert` does,
/// replacing an earlier entry of that key.
pub trait PutJson {
    /// Insert `value` as [`IntoJson`] converts it.
    fn put(&mut self, key: &str, value: impl IntoJson);
    fn put_value(&mut self, key: &str, value: Value);
    fn put_u64(&mut self, key: &str, value: u64);
    fn put_i64(&mut self, key: &str, value: i64);
    fn put_f64(&mut self, key: &str, value: f64);
    fn put_str(&mut self, key: &str, value: &str);
}

impl PutJson for Map<String, Value> {
    #[inline]
    fn put(&mut self, key: &str, value: impl IntoJson) {
        value.put_into(self, key);
    }

    #[inline(never)]
    fn put_value(&mut self, key: &str, value: Value) {
        self.insert(key.to_owned(), value);
    }

    #[inline(never)]
    fn put_u64(&mut self, key: &str, value: u64) {
        self.put_value(key, Value::Number(Number::from(value)));
    }

    #[inline(never)]
    fn put_i64(&mut self, key: &str, value: i64) {
        self.put_value(key, Value::Number(Number::from(value)));
    }

    #[inline(never)]
    fn put_f64(&mut self, key: &str, value: f64) {
        self.put_value(key, Value::from(value));
    }

    #[inline(never)]
    fn put_str(&mut self, key: &str, value: &str) {
        self.put_value(key, Value::String(value.to_owned()));
    }
}

/// Conversion into a [`Value`], equal to `serde_json::to_value` on every
/// implementing type (which never fails for them).
pub trait IntoJson: Sized {
    fn into_json(self) -> Value;

    /// Insert the converted value under `key`.
    #[inline]
    fn put_into(self, object: &mut Map<String, Value>, key: &str) {
        object.put_value(key, self.into_json());
    }
}

impl IntoJson for Value {
    #[inline]
    fn into_json(self) -> Value {
        self
    }
}

impl IntoJson for bool {
    #[inline]
    fn into_json(self) -> Value {
        Value::Bool(self)
    }
}

macro_rules! integer_into_json {
    ($put:ident, $wide:ty: $($ty:ty),*) => {$(
        impl IntoJson for $ty {
            #[inline]
            fn into_json(self) -> Value {
                Value::Number(Number::from(self))
            }

            /// `Number::from` widens every integer to the same `u64` or
            /// `i64` before it is stored, as this does.
            #[inline]
            #[allow(clippy::cast_lossless, clippy::cast_possible_wrap, clippy::unnecessary_cast)]
            fn put_into(self, object: &mut Map<String, Value>, key: &str) {
                object.$put(key, self as $wide);
            }
        }
    )*};
}

integer_into_json!(put_u64, u64: u8, u16, u32, u64, usize);
integer_into_json!(put_i64, i64: i8, i16, i32, i64, isize);

impl IntoJson for f32 {
    /// `Null` when not finite, as `to_value` gives.
    #[inline]
    fn into_json(self) -> Value {
        Value::from(self)
    }
}

impl IntoJson for f64 {
    /// `Null` when not finite, as `to_value` gives.
    #[inline]
    fn into_json(self) -> Value {
        Value::from(self)
    }

    #[inline]
    fn put_into(self, object: &mut Map<String, Value>, key: &str) {
        object.put_f64(key, self);
    }
}

impl IntoJson for &str {
    #[inline]
    fn into_json(self) -> Value {
        Value::String(self.to_owned())
    }

    #[inline]
    fn put_into(self, object: &mut Map<String, Value>, key: &str) {
        object.put_str(key, self);
    }
}

impl IntoJson for String {
    #[inline]
    fn into_json(self) -> Value {
        Value::String(self)
    }
}

impl<T: IntoJson> IntoJson for Option<T> {
    #[inline]
    fn into_json(self) -> Value {
        self.map_or(Value::Null, IntoJson::into_json)
    }
}

impl<T: IntoJson> IntoJson for Vec<T> {
    #[inline]
    fn into_json(self) -> Value {
        Value::Array(self.into_iter().map(IntoJson::into_json).collect())
    }
}

impl<T: IntoJson + Clone> IntoJson for &T {
    #[inline]
    fn into_json(self) -> Value {
        self.clone().into_json()
    }
}

impl<T: IntoJson + Clone> IntoJson for &[T] {
    #[inline]
    fn into_json(self) -> Value {
        Value::Array(self.iter().cloned().map(IntoJson::into_json).collect())
    }
}

impl<T: IntoJson, const N: usize> IntoJson for [T; N] {
    /// Out of line: one shared copy per element type and length.
    #[inline(never)]
    fn into_json(self) -> Value {
        Value::Array(self.into_iter().map(IntoJson::into_json).collect())
    }
}

/// `serde_json::json!` for an object literal with string-literal keys.
///
/// Nested objects recurse; `null` and `[]` are the values `json!` gives;
/// a nested array of expressions is converted as an array of one element
/// type through [`IntoJson`] (others do not compile); any other value is
/// moved through [`IntoJson`]. Entries are evaluated and inserted in order,
/// as `json!` does.
macro_rules! json_object {
    ({}) => {
        ::serde_json::Value::Object(::serde_json::Map::new())
    };
    ({ $($body:tt)+ }) => {{
        let mut object = ::serde_json::Map::new();
        $crate::json_out::json_object!(@entry object $($body)*);
        ::serde_json::Value::Object(object)
    }};
    (@entry $object:ident) => {};
    (@entry $object:ident $key:literal : null $(, $($rest:tt)*)?) => {
        $crate::json_out::PutJson::put_value(&mut $object, $key, ::serde_json::Value::Null);
        $crate::json_out::json_object!(@entry $object $($($rest)*)?);
    };
    (@entry $object:ident $key:literal : { $($map:tt)* } $(, $($rest:tt)*)?) => {
        $crate::json_out::PutJson::put_value(
            &mut $object,
            $key,
            $crate::json_out::json_object!({ $($map)* }),
        );
        $crate::json_out::json_object!(@entry $object $($($rest)*)?);
    };
    (@entry $object:ident $key:literal : [] $(, $($rest:tt)*)?) => {
        $crate::json_out::PutJson::put_value(&mut $object, $key, ::serde_json::json!([]));
        $crate::json_out::json_object!(@entry $object $($($rest)*)?);
    };
    (@entry $object:ident $key:literal : [ $($element:expr),+ $(,)? ] $(, $($rest:tt)*)?) => {
        $crate::json_out::IntoJson::put_into([$($element),+], &mut $object, $key);
        $crate::json_out::json_object!(@entry $object $($($rest)*)?);
    };
    (@entry $object:ident $key:literal : $value:expr $(, $($rest:tt)*)?) => {
        $crate::json_out::IntoJson::put_into($value, &mut $object, $key);
        $crate::json_out::json_object!(@entry $object $($($rest)*)?);
    };
}

pub(crate) use json_object;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use super::{IntoJson, PutJson};
    use serde_json::{Map, Value, json};

    /// `into_json`, `put_into` and `PutJson::put` against `to_value` and a
    /// `json!` object, value and serialized bytes.
    fn same<T: IntoJson + serde::Serialize + Clone>(value: T) {
        let expected = serde_json::to_value(value.clone()).unwrap();
        let actual = value.clone().into_json();
        assert_eq!(actual, expected);
        assert_eq!(actual.to_string(), expected.to_string());
        let mut inserted = Map::new();
        value.clone().put_into(&mut inserted, "k");
        let mut put = Map::new();
        put.put("k", value.clone());
        let object = json!({ "k": value });
        assert_eq!(
            Value::Object(inserted.clone()).to_string(),
            object.to_string()
        );
        assert_eq!(Value::Object(put).to_string(), object.to_string());
        assert_eq!(Value::Object(inserted), object);
    }

    #[test]
    fn conversions_match_to_value() {
        for value in [0u64, 1, u64::MAX] {
            same(value);
        }
        for value in [i64::MIN, -1, 0, 1, i64::MAX] {
            same(value);
            same(i32::try_from(value.clamp(i64::from(i32::MIN), i64::from(i32::MAX))).unwrap());
        }
        same(u32::MAX);
        same(usize::MAX);
        same(-0.0f64);
        same(1e-300f64);
        same(f64::MAX);
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.1, 1.0 / 3.0] {
            same(value);
        }
        for value in [f32::NAN, f32::INFINITY, 0.1f32, 3.0] {
            same(value);
        }
        same(true);
        same("quote \" and \u{1f600}");
        same(String::from("s"));
        same(Some(3u32));
        same(None::<u32>);
        same(Some(f64::NAN));
        same(vec![1u32, 2, 3]);
        same(Vec::<f64>::new());
        same(vec![Some(1.5f64), None]);
        same([1.0f64, -2.0, f64::NAN]);
        same(&vec![7usize]);
        same(json!({"b": [1, null], "a": {"c": "d"}}));
        same(vec![json!(null), json!({"x": 1})]);
        let slice: &[u32] = &[4, 5];
        same(slice);
    }

    #[test]
    fn objects_match_json_macro() {
        let count = 3usize;
        let maybe: Option<f64> = None;
        let name = String::from("n");
        let items = vec![json!({"k": 1})];
        let point = [0.1f64, -0.0, f64::NAN];
        let built = json_object!({
            "z": count, "a": {"nested": maybe, "deep": {}}, "mixed": json!([1, "x", null]),
            "none": null, "name": name.clone(), "items": items.clone(), "flag": true,
            "empty": [], "point": [point[0], point[1], point[2]], "rows": [[1u32, 2], [3, 4]],
            "a": 1.5, "negative": -3i32, "text": "t",
        });
        let expected = json!({
            "z": count, "a": {"nested": maybe, "deep": {}}, "mixed": [1, "x", null],
            "none": null, "name": name, "items": items, "flag": true,
            "empty": [], "point": [point[0], point[1], point[2]], "rows": [[1u32, 2], [3, 4]],
            "a": 1.5, "negative": -3i32, "text": "t",
        });
        assert_eq!(built, expected);
        assert_eq!(built.to_string(), expected.to_string());
        assert_eq!(json_object!({}), json!({}));
        let value: Value = json_object!({"only": 1u8});
        assert_eq!(value.to_string(), r#"{"only":1}"#);
    }
}
