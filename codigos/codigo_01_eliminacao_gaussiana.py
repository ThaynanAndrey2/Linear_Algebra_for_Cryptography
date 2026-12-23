"""Código 1 · Eliminação gaussiana e resolução de sistemas sobre Z_p (Capítulo 3).

O mesmo conjunto de vetores pode ser dependente sobre F_2 e independente
sobre F_3: o posto depende do corpo (Exercício 1.2).

    python -m codigos.codigo_01_eliminacao_gaussiana
"""
from codigos.comum import escalonar_mod, resolver_mod


def main():
    A = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
    print("pivôs sobre F_2:", escalonar_mod(A, 2)[1])   # [0, 1]    -> posto 2
    print("pivôs sobre F_3:", escalonar_mod(A, 3)[1])   # [0, 1, 2] -> posto 3
    print("solução de A x = (1,2,0) em F_3:", resolver_mod(A, [1, 2, 0], 3))  # [1, 0, 2]

    # Exercício 3.4: sistema incompatível é detectado
    try:
        resolver_mod(A, [1, 0, 0], 2)
    except ValueError as erro:
        print("A x = (1,0,0) sobre F_2:", erro)


if __name__ == "__main__":
    main()
