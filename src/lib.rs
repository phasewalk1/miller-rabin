use ark_ff::{One, Zero};
use rand::RngCore;
use curv::{arithmetic::{Converter, Integer, Modulo}, BigInt};

fn rng_bytes(len: usize, rng: &mut impl RngCore) -> Vec<u8> {
    let mut bytes = vec![0u8; len];
    rng.fill_bytes(&mut bytes);
    bytes
}

/// Miller-Rabin Primality Test
///
/// Probabilistic test to determine if n is prime.
///
/// Fermat's Little Theorem: If p is prime and a is not divisible by p, then
///     a^(p-1) ≡ 1 (mod p)
// TODO: Finish explaining the test
pub fn miller_rabin(n: &BigInt, k: u32) -> bool {
    let one = BigInt::one();
    let two = BigInt::from(2);
    let n_minus_one = n - &BigInt::from(1);

    match n {
        _ if n <= &one => return false,
        _ if n == &two => return true,
        _ if n == &BigInt::from(3) => return true,
        _ if n.mod_floor(&two) == BigInt::zero() => return false,
        _ => {}
    }

    // determine values of r and d such that n-1 = 2^r * d (with d odd)
    let mut r = 0u32;
    let mut d = n - &BigInt::from(1);

    // Continue dividing d by 2 until it becomes odd, counting the number of divisions (r)
    while d.mod_floor(&two) == BigInt::zero() {
        d = d.div_floor(&two);
        r += 1;
    }

    // Witness loop: repeat for k rounds
    let mut rng = rand::thread_rng();
    'outer: for _ in 0..k {
        // Sample a random witness a in the range [2, n-2]
        let a = generate_random_witness(n, &mut rng);
        // Compute x = a^d mod n
        let mut x = BigInt::mod_pow(&a, &d, n);
        if x == BigInt::one() || x == n_minus_one {
            continue; // This round is inconclusive, try another witness
        }

        // Square x repeatedly (up to r-1) and check if it becomes n-1
        for _ in 0..(r-1) {
            x = BigInt::mod_pow(&x, &two, n);
            if x == n_minus_one {
                continue 'outer;
            }
        }

        // If we never hit n-1, then n is composite
        return false;
    }

    true
}

/// Generate a random prime number candidate of a given bit length
///
/// We do this by generating a random odd number with the specified bit length.
/// Setting the MSB ensures bit length;
/// Setting the LSB ensures it's odd
pub fn generate_prime_candidate(bit_length: usize) -> BigInt {
    let mut rng = rand::thread_rng();
    let mut bytes = vec![0u8; (bit_length + 7) / 8];
    rng.fill_bytes(&mut bytes);
    let last = bytes.len() - 1;
    bytes[last] |= 1;                              // Make it odd (LSB)
    bytes[0] |= 1 << ((bit_length - 1) % 8);       // Set the highest bit (MSB)
    BigInt::from_bytes(&bytes)
}

/// Generate a random witness for the Miller-Rabin test
/// in the range [2, n-2] -- a=0 is useless, a=1 always gives 1,
/// and a=n-1 always gives 1 (by FLT), so we want to avoid those values.
///
/// We're mapping a random value into [2, n-2] -- size of that range is
/// (n-2) - 2 + 1 = n-3. We take the random value, reduce it (mod n-3), which
/// gives a value in [0, n-4], and then add 2 to shift it to [2, n-2].
pub fn generate_random_witness(n: &BigInt, rng: &mut impl RngCore) -> BigInt {
    let n_bytes = n.to_bytes().len();
    let two = BigInt::from(2);
    let n_minus_three = n - &BigInt::from(3);
    loop {
        let bytes = rng_bytes(n_bytes, rng);
        // Reduce the random bytes to a value in [0, n-4], then shift to [2, n-2]
        let a = BigInt::from_bytes(&bytes).mod_floor(&n_minus_three) + &two;
        if a >= two && a <= (n - &two) {
            return a;
        }
    }
}

pub struct PrimeGenerator {
    bit_length: usize,
    rounds: u32,
}

impl Default for PrimeGenerator {
    fn default() -> Self {
        Self {
            bit_length: 1024,
            rounds: 40,
        }
    }
}

impl PrimeGenerator {
    pub fn generate(&self) -> BigInt {
        loop {
            let candidate = generate_prime_candidate(self.bit_length);
            if miller_rabin(&candidate, self.rounds) {
                return candidate;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_primes() {
        let primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 97];
        for p in primes {
            assert!(
                miller_rabin(&BigInt::from(p), 40),
                "{p} should be prime"
            );
        }
    }

    #[test]
    fn small_composites() {
        let composites = [4, 6, 8, 9, 10, 15, 21, 25, 100, 221];
        for c in composites {
            assert!(
                !miller_rabin(&BigInt::from(c), 40),
                "{c} should be composite"
            );
        }
    }

    #[test]
    fn carmichael_numbers() {
        // These fool the Fermat test but Miller-Rabin should catch them
        let carmichaels = [561, 1105, 1729, 2465, 6601];
        for c in carmichaels {
            assert!(
                !miller_rabin(&BigInt::from(c), 40),
                "{c} is a Carmichael number, should be composite"
            );
        }
    }

    #[test]
    fn edge_cases() {
        assert!(!miller_rabin(&BigInt::from(0), 40));
        assert!(!miller_rabin(&BigInt::from(1), 40));
        assert!(miller_rabin(&BigInt::from(2), 40));
        assert!(miller_rabin(&BigInt::from(3), 40));
    }

    #[test]
    fn generate_large_prime() {
        let pgen = PrimeGenerator {
            bit_length: 1024,
            rounds: 40,
        };
        let prime = pgen.generate();
        // Verify it passes a second independent check
        assert!(miller_rabin(&prime, 40));
        // Verify bit length is correct
        assert!(prime.to_bytes().len() == 1024/8);

        println!("Generated prime passed Miller-Rabin test: {}", prime);
    }
}

