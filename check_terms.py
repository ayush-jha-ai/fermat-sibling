import gmpy2

def main():
    for x in range(1, 21):
        F = gmpy2.mpz(2)**(2**x) + 1
        a = (3*F*F - 4*F + 3)//2
        print(x, gmpy2.num_digits(a), "digits", gmpy2.is_prime(a))

if __name__ == "__main__":
    main()