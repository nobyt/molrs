fn main() {
    for name in std::env::args().skip(1) {
        let n = name2struct::normalize::normalize(&name);
        println!("{}", n.text);
        let p = name2struct::parser::Parser::new(&n.text);
        for (i, w) in p.parse().parts.iter().take(3).enumerate() {
            println!("--- alt {i}\n{w:#?}");
        }
    }
}
