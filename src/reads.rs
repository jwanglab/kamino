/// One read's contribution to one clone call.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReadSupport {
    /// Read name, without any detector-specific suffix.
    pub name: String,
    /// Half-open `[start, end)` sub-range of the read the method used.
    pub span: (usize, usize),
    /// True if the method used the reverse complement of that sub-range.
    pub rc: bool,
}

impl ReadSupport {
    pub fn new(name: impl Into<String>, start: usize, end: usize, rc: bool) -> Self {
        ReadSupport { name: name.into(), span: (start, end), rc }
    }

    /// Length of the contributing sub-range.
    pub fn len(&self) -> usize {
        self.span.1.saturating_sub(self.span.0)
    }

    /// True when the sub-range is empty.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}
