//! 1 つの名前の読み直し全体にかける時間の上限。



thread_local! {
    /// 最上位の parse の開始時刻と入れ子の深さ。読み直しの経路は互いに parse を呼ぶので、長い名前が
    /// 読めないと再解析が掛け算で増える (600 文字の核酸の名前で数分): 予算を越えたら読み直しをやめる
    static PARSE_CLOCK: std::cell::Cell<(Option<std::time::Instant>, u32)> = const { std::cell::Cell::new((None, 0)) };
}

/// 1 つの名前の読み直し全体にかける時間の上限
const PARSE_BUDGET: std::time::Duration = std::time::Duration::from_secs(4);

pub(crate) struct ParseClockGuard;

impl ParseClockGuard {
    pub(crate) fn enter() -> Self {
        PARSE_CLOCK.with(|c| {
            let (start, depth) = c.get();
            c.set((if depth == 0 { Some(std::time::Instant::now()) } else { start }, depth + 1));
        });
        ParseClockGuard
    }
}

impl Drop for ParseClockGuard {
    fn drop(&mut self) {
        PARSE_CLOCK.with(|c| {
            let (start, depth) = c.get();
            c.set((if depth <= 1 { None } else { start }, depth.saturating_sub(1)));
        });
    }
}

pub(crate) fn over_budget() -> bool {
    PARSE_CLOCK.with(|c| c.get().0.is_some_and(|t| t.elapsed() > PARSE_BUDGET))
}
