import matplotlib.pyplot as plt
import networkx as nx
from fractions import Fraction

def isotropic_line_bruteforce(Q, p):
    # slightly less naive brute force
    # O(p^n)
    found = set()
    F = FiniteField(p) # F_p
    lines = set()
    for v in VectorSpace(F, Q.dim()):
        if v==0 or tuple(v) in found:
            continue
        if Q(v.lift()) % p == 0:
            lines.add(tuple(v))
        for c in F:
            w = c * v
            found.add(tuple(w))
    return lines

def p_neighbour_graph(reps, p):
    # Input:  list of quadratic forms (reps), prime (p)
    # Output: [A, [[L p-neighbours], [L2 p-neighbours], ... , [ln p-neighours]] ]
    dim = len(reps)
    A = zero_matrix(ZZ, dim, dim)
    neighbours = [] # rep[0] neighbours, rep[1] neighbours, ... (in QF)
    for i, rep in enumerate(reps):
        qf = Gram_matrix_to_QF(rep)
        isotropic_lines = isotropic_line_bruteforce(qf, p)
        current_neighbours = []
        for v in isotropic_lines:
            found_neighbour = qf.find_p_neighbor_from_vec(p, vector(ZZ, v))
            current_neighbours.append(found_neighbour)
            for j, other_rep in enumerate(reps):
                if not found_neighbour.is_globally_equivalent_to(Gram_matrix_to_QF(other_rep)):
                    continue
                A[i,j] += 1 
        neighbours.append(current_neighbours)
    return [A, neighbours]
        
            


def random_positive_definite_matrix(dim):
    # utilises the Cholesky decomposition (A = LL^T)
    # as this will always return a pos-def matrix
    # this ensures bilinear non degenerativity and
    # allows us to use sage's is_globally_equivalent_to() - Sage's implementation of the Plesken-Souvignier algorithm
    max_rand = 7 # this value is arbitrary, 7 was chosen simply for computational ease
    mat = zero_matrix(ZZ, dim)
    for i in range(dim):
        for j in range(dim):
            if i <= j:
                mat[j, i] = randint(1, max_rand)
    return mat * mat.transpose()

def random_genus(dim, max_h):
    # returns a positive definite genus of dimension [dim]
    # ensures class number in [3, max_h]
    h = max_h + 1
    while h > max_h or h < 3:
        Gram_seed = random_positive_definite_matrix(dim)
        genus = Genus(Gram_seed)
        reps = genus.representatives()
        h = len(reps)
    return [genus, reps]

def Gram_matrix_to_QF(Gram):
    # as the tin says, takes a Gram matrix and returns quadratic form
    dim = Gram.nrows()
    coeffs = []
    for i in range(dim):
        for j in range(dim):
            if i < j:
                coeffs.append(2 * Gram[i, j])
            if i == j:
                coeffs.append(Gram[i, j])
    return QuadraticForm(ZZ, dim, coeffs)

def print_neighbours(reps, neighbours, p):
    # small helper function to list p-neighbours
    for i, rep in enumerate(reps):
        print(f'------\n{rep} {p}-neighbours:')
        for qf in neighbours[i]:
            print(f'\n{qf.matrix()/2}')

def explore_genus(genus, p_list, reps = None):
    if not reps:
        reps = genus.representatives()
    T = [] # in p_list order
    for p in p_list:
        A, _ = p_neighbour_graph(reps, p) # A will be a Hecke operator
        T.append(A)
        print(f'T_{p}: \n{A}\n')
        graph_plot_from_adj(A) 
    # now compute matrix where M_ij = 1 iff T_iT_j=T_jT_i, 0 otherwise
    # this should always produce M_ij = 1 [a result about Hecke operators]
    mat = zero_matrix(ZZ, len(T), len(T))
    for i, T_i in enumerate(T):
        for j, T_j in enumerate(T):
            if T_i * T_j == T_j * T_i:
                mat[i,j] = 1
    print(mat)
    return T
    
def graph_plot_from_adj(A):
    G = nx.from_numpy_array(A.numpy(), create_using=nx.DiGraph)
    plt.figure(figsize=(7, 7))
    pos = nx.spring_layout(G, seed=42) 
    my_style = "arc3, rad=0.15"
    nx.draw_networkx_nodes(G, pos, node_color="lightblue", node_size=600)
    nx.draw_networkx_labels(G, pos, font_weight="bold")

    nx.draw_networkx_edges(
        G,
        pos,
        edge_color="gray",
        arrows=True,
        arrowsize=20,
        arrowstyle='-|>',
        connectionstyle=my_style  
    )

    edge_labels = nx.get_edge_attributes(G, 'weight')

    nx.draw_networkx_edge_labels(
        G, 
        pos, 
        edge_labels=edge_labels, 
        font_color='red',
        font_size=10,
        connectionstyle=my_style,
        label_pos=0.35  
    )

    plt.axis('off')
    plt.show()

def external_genera_traversal(genus, reps):
    # an experimental function to abuse Kneser's method in order to move to a new genus in a structured step 
    disc = genus.determinant()
    divs = prime_divisors(disc)
    p = divs[-1]
    if p == 2:
        print("invalid genus, returning...")
        return
    print(f'prime {p} chosen for disc {disc} := {divs} ...')
    rep = reps[0]
    qf = Gram_matrix_to_QF(rep)
    isotropic_lines = isotropic_line_bruteforce(qf, p)
    v = isotropic_lines.pop()
    found_neighbour = qf.find_p_neighbor_from_vec(p, vector(ZZ, v))
    genus_prime = Genus(found_neighbour.matrix()/2)
    print(f'genus input == output: {genus == genus_prime}')
    print(f'genus input:\n{genus}\n\ngenus output:\n{genus_prime} with disc = {genus_prime.determinant()}')
    print(f'\n====\ngenus 1: mass = {genus.mass()}, h = {len(reps)}\n\ngenus 2: mass = {genus_prime.mass()}, h = {len(genus_prime.representatives())}')

## below are the functions as from the p-adics introductory report ##

def p_adic_valuation(p, num):
    # returns the val(num)_p, the valuation of num in p-adic
    parsed_num = num.split('/')
    num = int(parsed_num[0])
    if len(parsed_num)>1: # handle rationals
        den = int(parsed_num[1])
        return p_adic_valuation(p, str(num)) - p_adic_valuation(p, str(den))
    if num == 0:
        return float("inf") # by def
    it = 0
    while (num % p == 0):
        num //= p
        it += 1
    return it

def p_adic_abs(p, num):
    return p ** (-1 * p_adic_valuation(p, num))

def p_adic_distance(p, x, y):
    difference = str(Fraction(x) - Fraction(y))
    # requires import 'from fractions import Fraction'
    return p_adic_abs(p, difference)

def p_adic_expansion(p, num, N):
    # this only computes the coefficients of the expansion,
    # what we do with them depends on if num is a p-adic
    # number or integer
    parsed_num = num.split('/')
    a = int(parsed_num[0])
    b = int(parsed_num[1])
    indicator = p_adic_abs(p, num)
    if indicator > 1: # then num is a p-adic number
        a = int(a / (p ** p_adic_valuation(p, str(a))))
        b = int(b / (p ** p_adic_valuation(p, str(b))))
    q = 0
    p_exp_n = 1
    coeffs = []
    for n in range (N):
        m = a-(b*q)
        m //= p_exp_n
        b_inverse = pow(b, -1, p)
        a_n = (m * b_inverse) % p
        q = q + a_n*(p_exp_n)
        p_exp_n *= p
        coeffs.append(int(a_n))
    return coeffs
