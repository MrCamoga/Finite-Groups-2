from functools import reduce
from sympy import isprime, gcd, lcm, factorint
from operator import itemgetter
from random import randint
import typing
from itertools import product,combinations

"""

DONE:
isNormal                                                                        ✓
Inn(G)                                                                          ✓
conjugacy class                                                                 ✓
Z(G)                                                                            ✓
centralizer                                                                     ✓
left/right cosets                                                               ✓
quotient group                                                                  ✓
powers of an element                                                            ✓
symmetric group                                                                 ✓
alternating group                                                               ✓
normalizer                                                                      ✓
commutator [g,h] = g-1h-1gh                                                     ✓
false witnesses group                                                           ✓
conjugacy classes                                                               ✓
Out(G) = Aut(G)/Inn(G)                                                          ✓
fast inverse                                                                    ✓
GL, PGL, PSL                                                                    ✓
automorphism from generators                                                    ✓
generalized symmetric group                                                     ✓
generalized quaternion group                                                    ✓
dicyclic group                                                                  ✓
central product                                                                 ✓
homomorphisms class                                                             ✓
subset/subgroup class                                                           ✓
isCyclic                                                                        ✓
Aut(G)                                                                          ✓
GL                                                                              ✓
PGL                                                                             ✓
Out(G)                                                                          ✓
commutator subgroup
wreath product
change the semidirect product f from array of automorphisms to an actual function
derived series
isSolvable
hyperoctahedral group
lower central series

TODO:
quotient of group whose elements are lists cannot return cosets because lists are not hashable

restriction of a function
metacyclic group

determinant function
SO,O

define group from generators and relations, for example G = < a,b,c,d | a3=b3=c3=d3=1, ab=ba, cac-1=ab-1, ad=da, bc=cb, bd=db, dcd-1=ab-1c > 

implement finite fields for GL, AGL, SL, ,...
center of semidirect product
fast order for predefined groups
Write permutations as disjoint cycles (enumerate partitions of n etc), this could be useful for conjugacy classes
Change Symmetric.__lehmerinv and Alternating.__index from O(n^2) to O(n)
compute orders in O(n)
isIsomorphic (check cardinals, cyclic, abelian, element orders conjugacy classes,...)
isSimple

Aut(G) (as subgroup of Sn)
Aut, Inn, Out of direct, semidirect, central products, quotient group,...
Sylow subgroups, normal subgroups, subgroups
lattice of subgroups   ----> get maximal subgroups
get set of generators
reduce set of generators on Group.subgroup()
composition series
if the upper central series is trivial it returns C1 - C1
quotient group: is abelian / is cyclic / simple


character table

optimize Units()

simple groups
sporadic groups

Groups that don't work yet:
    Subgroup
    SL, PSL
    Aut2
    Holomorph: needs Aut2


Duplicated methods/classes:

centralizer2 >?? centralizer
Units2 > Units
"""

class Group:
    def __init__(self, n: int, e: callable, op: callable):
        self.element = e
        self.op = op
        self.card = n
        self.abelian = None
        self.cyclic = None
        self.simple = None
        self.id = None

    def __len__(self):
        return self.card

    def multiply(self, H: iter, K: iter) -> set:
        """
            HK = {h*k : h∈H, k∈K}
        """
        HK = set()
        for h in H:
            for k in K:
                HK.add(self.op(h, k))
        return HK

    def order(self, g: int) -> int:
        p = g
        order = 1
        while True:
            p = self.op(p, g)
            if p == g:
                return order
            order += 1

    def exponent(self) -> int:
        """
            lcm of all orders
        """
        return lcm(list(self.orders(True).keys()))

    def subgroup(self, gens: typing.Union[list,set]) -> set:
        """
            Returns subgroup generated by gens
        """

        if self.isAbelian():
            S = [self.powers(g) for g in gens]
            H = reduce(lambda H,K: self.multiply(H,K), S)
            return H
        
        H = {self.identity()}
        size = 0
        while len(H) != size:
            size = len(H)
            for g in gens:
                for h in list(H):
                    H.add(self.op(h,g))

        return H

    def normalClosure(self, gens):
        return self.subgroup({self.rightconjugate(g,k) for g,k in product(self,gens)})

    def normalSubgroups(self):
        return {frozenset(self.multiply(i,j)) for i,j in combinations({frozenset(self.normalClosure({g})) for g in self},2)}

    def normalSubgroups2(self):
        from itertools import chain
        
        C = sorted(list(self.conjugacyClasses()),key=lambda x:len(x))
        h = {}  # indices de clases de conjugación de cada elemento

        def nc(x):  # indices de clases de conjugación que forman la clausura normal
            H = self.subgroup(C[h[x]]) # Clausura normal de un elemento = Subgrupo generado por clase de conjugación
            return frozenset(h[g] for g in H)
        
        for i, Cl in enumerate(C):
            for x in Cl:
                h[x]=i

        s = {nc(x) for x in self} # subgrupos normales

        prod = {(i,j): {h[self.op(a,b)] for a,b in product(C[i],C[j])}  for i,j in product(range(len(C)),repeat=2)} # product of conjugacy classes
    
        prev_len = 0
        while len(s) != prev_len:
            prev_len = len(s)
            s2 = {frozenset(chain.from_iterable(prod[(i,j)] for i,j in product(a,b))) for a,b in combinations(s,2)}
            s = s2.union(s)
        return s

    def powers(self, g: int) -> list:
        """
            <g> = {g^k : k∈N}
        """
        p = [g]
        while True:
            t = self.op(p[-1], g)
            if t == g:
                return p
            p.append(t)

    def identity(self) -> int:
        """
            Returns identity element
        """
        if self.id is None:
            self.id = self.powers(0)[-1]
        return self.id

    def automorphism(self, genimg: dict) -> list:
        """
            Get automorphism defined by the images of the generators
            genimg = {g:f(g) for g in gens}
        """
        bijection = [self.identity()]*self.card

        H = {self.identity()}

        for g, f in genimg.items():
            bijection[g] = f

        while len(H) != self.card:
            for g in genimg.keys():
                for h in list(H):
                    p = self.op(h, g)
                    if p not in H:
                        bijection[p] = self.op(bijection[h], bijection[g])
                        H.add(p)

        return bijection

    def Syl(self, p: int) -> typing.List[set]:
        """
            Returns all sylow p-subgroups
        """
        if not isprime(p):
            return None

        if self.isAbelian():
            order = p
            o = self.orders(1)
            s = {self.identity()}
            for i in range(1,factorint(self.card)[p]+1):
                if order in o:
                    s = s.union(o[order])
                    order *= p
                else:
                    break
            return s
        
        m = self.card
        k = 0

        while m % p == 0:
            m //= p
            k += 1

        order = {o for o in range(1, m+1, p) if m % o == 0}

        # if k == 0:
        # return None
        ##

##    def centralizerSet(self,S):
##        """
##            {g∈G : gs=sg ∀s∈S}
##        """
        

    def centralizer(self, s: int) -> set:
        """
            {g∈G : gs=sg}
        """
        if self.isAbelian():
            return {g for g in self}

        C = {self.identity(), s}

        H = {g for g in self}

        while len(H) > 0:
            g = H.pop()
            if self.op(g, s) == self.op(s, g):
                powers = self.powers(g)
                C.add(g)
                for p in powers:
                    if p not in H:
                        continue
                    H.remove(p)
                    C.add(p)

        return C

    def centralizer2(self, s: int) -> set:
        return {g for g in self if self.op(g, s) == self.op(s, g)}

    def normalizer(self, H: typing.Union[set,list]) -> set:
        if self.isAbelian():
            return {g for g in self}
        return {g for g in self if self.leftcoset(H, g) == self.rightcoset(H, g)}

    def normalizer2(self, H: typing.Union[set,list]) -> set:
        if self.isAbelian():
            return {g for g in self}

        N = set(H)

        for g in self:
            if g in N:
                continue
            if self.leftcoset(H, g) == self.rightcoset(H, g):
                powers = [g]
                p = self.op(g, g)
                while p not in N:
                    powers.append(p)
                    p = self.op(p, g)

                for n in list(N):
                    for m in powers:
                        N.add(self.op(n, m))
        return N

    def orders(self, Dict: bool = False, H = None) -> typing.Union[dict,list]:
        o = {self.identity(): 1}
        H = self if H is None else H
        elements = {g for g in H}

        while len(elements) > 0:
            g = elements.pop()
            powers = self.powers(g)
            orderg = len(powers)
            o[g] = orderg

            for i in range(len(powers)):
                if powers[i] in o:
                    continue
                o[powers[i]] = orderg//gcd(i+1, orderg)
                elements.remove(powers[i])
            
        if Dict:
            h = dict()
            for k, v in o.items():
                h.setdefault(v, set()).add(k)
            return h
        return [o[i] for i in H]

    def center(self) -> set:
        """
            Z(G) = {g∈G : gs=sg ∀s∈G}
        """
        if self.abelian:
            return {k for k in self}
        Z = {self.identity()}
        for g in self:
            if g in Z:
                continue
            b = False
            for s in self:
                if s in Z:
                    continue
                if self.op(s, g) != self.op(g, s):
                    b = True
                    break
            if b:
                continue
            powers = [g]
            while True:
                t = self.op(g, powers[-1])
                if t == self.identity() or t in Z:
                    break
                powers.append(t)
            for s in list(Z):
                for x in powers:
                    Z.add(self.op(x, s))

        return Z

    def derivedSubgroup(self):
        """
            Commutator subgroup
            [G,G] = {g-1h-1gh : g,h∈G}
        """
        
        if self.generators is not None:
            D = self.normalClosure({self.commutator(x,y) for x,y in combinations(self.generators,2)})
        D = self.commutatorSub(self,self)
        #D.abelian = True
        return D

    def abelianization(self):
        return self/self.derivedSubgroup()

    def commutatorSub(self,H,K):
        """
            Commutator subgroup of subgroups H and K
            [H,K] = {h-1k-1hk : h∈H,k∈K}
        """
        from groups import Subgroup
        
        S = {self.identity()}
        for h in H:
            for k in K:
                S.add(self.commutator(h,k))
        return S
            
    def derivedSeries(self):
        """
            G_{0} = G
            G_{i+1} = [G_{i},G_{i}] = G_{i}'
        """
        S = [self]
        from groups import Subgroup
        if self.isAbelian():
            if self.card > 1:
                return S + [Subgroup(self,H=[self.identity()])]
            else:
                return S
        while True:
            C = Subgroup(self, H=S[-1].derivedSubgroup())
            if len(C) == len(S[-1]):
                return S
            S.append(C)

    def upperCentralSeries(self):
        """
            Z^{0}(G) = {e}
            Z^{i+1}(G) = π^{-1}(Z(G/Z^{i}(G)))    where π: G -> G/Z^{i}(G) is the natural projection 
        """
        if self.card == 1:
            return [{self.identity()}]
        S = [{self.identity()},self.center()]
        Q = self/S[-1]
        while True:
            Z = Q.center()
            N = set().union(*(Q.eindex(k) for k in Z))
            if len(N) == len(S[-1]):
                return S
            S += [N]
            Q = self/N
    
    def lowerCentralSeries(self): # FIX
        """
            G_{0} = G
            G_{i+1} = [G_{i},G]
        """
        S = [set(self)]
        if self.isAbelian():
            if self.card > 1:
                return S + [Subgroup(self,H=[self.identity()])]
            else:
                return S
        while True:
            C = self.commutatorSub(S[-1],self)
            if len(C) == len(S[-1]):
                return S
            S.append(C)

    def isPerfect(self) -> bool:
        """
            [G,G] == G
        """
        return len(self.derivedSeries()) == 1

    def perfectCore(self):
        """
            Largest perfect subgroup. Limit of the derived series
        """
        return self.derivedSeries()[-1] 

    def nilpotencyClass(self) -> int:
        """
            Nilpotency class of the group
            Returns -1 if not nilpotent
        """
        s = self.upperCentralSeries()
        if len(s[-1])==self.card:
            return len(s)-1
        return -1

    def isNilpotent(self) -> bool:
        """
            Upper central series end in the whole subgroup
        """
        if self.isPGroup():
            return True
        return len(self.upperCentralSeries()[-1]) == self.card

    def isPGroup(self) -> bool:
        return len(factorint(self.card)) == 1
    
    def pow(self, g: int, i: int) -> int:
        """
            g^i
        """
        p = self.identity()
        while i > 0:
            if i & 1:
                p = self.op(p, g)
            g = self.op(g, g)
            i >>= 1
        return p

    def inverse(self, g: int) -> int:
        """
            g^-1
        """
        p = g
        while True:
            tmp = self.op(p, g)
            if tmp == self.identity():
                return p
            p = tmp

    def leftconjugate(self, g: int, x: int) -> int:
        """
            gxg-1
        """
        return reduce(self.op, [g, x, self.inverse(g)])

    def rightconjugate(self, g: int, x: int) -> int:
        """
            g-1xg
        """
        return reduce(self.op, [self.inverse(g), x, g])

    def commutator(self, g: int, h: int) -> int:
        """
            g-1h-1gh
        """
        return reduce(self.op, [self.inverse(self.op(h, g)), g, h])

    def leftcoset(self, H: iter, g: int) -> set:
        """
            gH = {gh : h∈H}
        """
        return {self.op(g, h) for h in H}

    def rightcoset(self, H: iter, g: int) -> set:
        """
            Hg = {hg : h∈H}
        """
        return {self.op(h, g) for h in H}

    def conjugacyClass(self, x: int) -> set:
        """
            Cl(x) = {g-1xg : g∈G}
        """
        return {self.leftconjugate(g, x) for g in self}

    def conjugacyClasses(self) -> typing.List[set]:
        Cl = []

        for i in self:
            b = False
            for C in Cl:
                if i in C:
                    b = True
                    continue
            if not b:
                Cl.append(self.conjugacyClass(i))
        return Cl

    """
        Returns {"Cl":(number of elements, representative)}
    """
    def conjugacyClassesSummary(self) -> typing.List[set]:
        Cl = self.conjugacyClasses()
        Cl.sort(key=lambda x: len(x))
        o = {}
        s = {}

        def toBase26(n):
            res = ""
            while n>0:
                res = chr(65+(n-1)%26)+res
                n = (n-1)//26
            return res

        for C in Cl:
            order = self.order(next(iter(C)))
            o[order] = o.get(order,0) + 1
            s[str(order)+toBase26(o[order])] = (len(C), C.pop())
        return s

# Character tables



    def characterTableAbelian(self):
        gens = list(self.generators)
        o = [self.order(g) for g in gens]
        table = [list(range(len(self)))] + [[0]*len(self) for k in range(len(self))]
        for i,imgs in enumerate(product(*(list(range(order)) for order in o))):
            for powers in product(*(list(range(order)) for order in o)):
                g = reduce(lambda a,b: self.op(a,b), (self.pow(*g) for g in zip(gens,powers)))
                table[i+1][g] = reduce(lambda a,b: a*b, (RootsUnity(o[j],(imgs[j]*powers[j])%o[j]) for j in range(len(gens))))

        return table

    def characterTableCyclic(self): #[list(range(len(self)))] +
        return [[RootsUnity(len(self),(j*i)%len(self)) for i in range(len(self))] for j in range(len(self))]




                
    def isSubgroup(self, H: typing.Union[list,set]) -> bool:
        from groups import Subgroup
        if self.card % len(H) != 0:
            return False
        if type(H) is Subgroup:
            H = H._H
        for h in H:
            for k in H:
                if self.op(h, k) not in H:
                    return False
        return True

    def isNormal(self, H: typing.Union[list,set]) -> bool:
        """
            Test if H is normal in G
            H = list/set with indices of elements of G
        """
        if not self.isSubgroup(H):
            return False
        if self.card == 2*len(H) or self.isAbelian():
            return True

        H = set(H)

        S = {self.identity()}

        for h in H:
            if h in S:
                continue
            for g in self:
                if not self.leftconjugate(g, h) in H:
                    return False
            powers = [h]
            while True:
                t = self.op(h, powers[-1])
                if t == self.identity() or t in S:
                    break
                powers.append(t)
            for s in list(S):
                for x in powers:
                    S.add(self.op(x, s))
        return True

    def isAbelian(self) -> bool:
        """
            Returns true if G is abelian
        """
        if self.abelian != None:
            return self.abelian
        elif self.cyclic:
            self.abelian = True
            return True
        else:
            S = {self.identity()}
            for g in self:
                if g in S:
                    continue
                for s in S:
                    if self.op(s, g) != self.op(g, s):
                        self.abelian = False
                        return False
                powers = [g]
                while True:
                    t = self.op(g, powers[-1])
                    if t == self.identity() or t in S:
                        break
                    powers.append(t)

                for s in list(S):
                    for x in powers:
                        S.add(self.op(x, s))

            self.abelian = True
        return self.abelian

    def isCyclic(self) -> bool:
        if self.cyclic == None:
            if isprime(self.card):
                self.cyclic = True
                self.abelian = True
                self.simple = True
                return True
            if not self.isAbelian():
                self.cyclic = False
                return False
            self.cyclic = self.card in self.orders(True)
            return self.cyclic
        return self.cyclic

    def isSolvable(self) -> bool:
        if self.solvable != None:
            return self.solvable

        if self.card == 1:
            self.solvable = True
            return True
        
        if self.card < 60:
            self.solvable = True
            return True

        factors = factorint(self.card)

        if all(p==1 for p in factors.values()) or self.card%2==1 or len(factors) <= 2: # Square free order => solvable, Feit-Thomson, Burnside
            self.solvable = True
            return True
        
        D = self.derivedSeries()
        self.solvable = len(D[-1])==1
        return self.solvable
            

    def isSimple(self) -> bool:
        if self.simple != None:
            return self.simple

        if self.isSolvable():
            self.simple = False
            return False

        # TODO analize sylow subgroups

        return None

    def isIsomorphic(self, other) -> bool:
        if repr(self) == repr(other):
            return True
        if self.card != other.card or (self.isAbelian() != other.isAbelian()) or (self.isCyclic() != other.isCyclic()):
            return False

        o1 = self.orders(True)
        o2 = other.orders(True)

        lo1 = {k:len(v) for k,v in o1}
        lo2 = {k:len(v) for k,v in o2}

        if lo1 != lo2:
            return False
        elif self.isAbelian() and other.isAbelian():
            return True

        if G.conjugacyClassesSummary() != E.conjugacyClassesSummary(): # TODO
            return False
        
        # TODO

    def __iter__(self):
        return GroupIter(self)

    def __truediv__(self, N: set):
        from groups import Quotient
        return Quotient(self, N)

    def __mul__(self, H):
        from groups import Direct
        return Direct(self, H)

    def __pow__(self, n: int):
        from groups import Direct
        return Direct([self]*n)

    def __getitem__(self, i: int):
        return self.element(i)

    def __eq__(self, H):
        return self.isIsomorphic(H)

class GroupIter():
    def __init__(self, G):
        self.G = G
        self.index = 0

    def __next__(self):
        if self.index < self.G.card:
            g = self.index
            self.index += 1
            return g
        raise StopIteration()

def cayleyTable(G, truerepr: bool =False) -> None:
    """
    truerepr        True prints element name
                    False prints element index
    """
    if truerepr:
        T = ([G[G.op(j, i)] for i in G]for j in G)
    else:
        T = ([G.op(j, i) for i in G]for j in G)

    for i in T:
        print(",".join(str(j) for j in i))


def functioninverse(f:list) -> list:
    g = [None]*len(f)
    for i in range(len(f)):
        g[f[i]] = i
    return g

def composition(f: list, g: list) -> list:
    """
    Returns g◦f
    """
    return list(itemgetter(*f)(g))

def testassocrand(H: Group, n: int) -> bool:
    for _ in range(n):
        a,b,c = (randint(0,H.card-1) for _ in range(3))
        if H.op(H.op(a,b),c) != H.op(a,H.op(b,c)):
            print("Non associative",a,b,c)
            print(H.op(H.op(a,b),c), H.op(a,H.op(b,c)))
            return False
    return True

def count_partitions(n: int) -> int:
    if n < 0:
        return 0
    if n < 2:
        return 1
    
    dp = [0] * (n + 1)
    dp[0] = 1

    for i in range(1, n):
        for j in range(1, n + 1):
            if i <= j:
                dp[j] += dp[j - i]
    
    return dp[-1]+1

def count_abelian_groups(n: int) -> int:
    if n < 1:
        return 0
    if n < 4:
        return 1
    
    f = factorint(n)
    
    count = {}
    for i in f.values():
        count[i] = count.get(i, 0) + 1

    return reduce(lambda a,b: a*b, (count_partitions(k)**v for k,v in count.items()))

def count_groups(order: int) -> int:
    """
        Counting groups: gnus, moas and other exotica https://www.math.auckland.ac.nz/~obrien/research/gnu.pdf
        OEIS A000001: Number of groups of order n. https://oeis.org/A000001
        Enumeration of groups whose order factorises in at most 4 primes: https://arxiv.org/pdf/1702.02616.pdf
    """
    if order <= 0:
        return 0
    if order < 4:
        return 1
    f = factorint(order)

    l = list(f.items())
    l.sort(key=itemgetter(0))

    def w(r,s):
        return 1 if r%s==0 else 0
    
    if len(l) == 1: # p-group
        p,power = l[0]
        if power <= 2:
            return power
        if power == 3:
            return 5
        if power == 4:
            return 14 if p == 2 else 15
        if power == 5:
            if p == 2:
                return 51
            if p == 3:
                return 67
            return 61 + 2*p + 2*gcd(p-1,3) + gcd(p-1,4)
        if power == 6:
            if p == 2:
                return 267
            if p == 3:
                return 504
            return 344 + 39*p + 3*p**2 + 24*gcd(p-1,3) + 11*gcd(p-1,4) + 2*gcd(p-1,5)
        if power == 7:
            if p == 2:
                return 2328
            if p == 3:
                return 9310
            if p == 5:
                return 34297
            return 2455 + 707*p + 170*p**2 + 44*p**3 + 12*p**4 + 3*p**5 + (291+44*p+4*p**2)*gcd(p-1,3) + (135+19*p+p**2)*gcd(p-1,4) + (31+3*p)*gcd(p-1,5) + 4*gcd(p-1,7) + 5*gcd(p-1,8) + gcd(p-1,9)
        if power < 11 and p == 2:
            return [56092,10494213,49487365422][power-8]
        return -1
    if len(l) == 2:
        a,b = l[0][1],l[1][1] # exponents
        if a==b==1:           # pq
            return 1 if gcd(l[0][0],l[1][0]-1) == 1 else 2
        if {a,b} == {1,2}:          #p^2q
            p,q = l[0][0],l[1][0]
            if b == 2:
                p,q=q,p
            
            if q == 2:
                return 5
            return 2 + (q+5)/2*w(p-1,q) + w(p+1,q) + 2*w(q-1,p) + w(q-1,p**2)
        
        if {a,b} == {1,3}:          #p^3q
            p,q = l[0][0],l[1][0]
            if b == 3:
                p,q=q,p
            if p==2 and q==3:
                return 15
            if p==2 and q==7:
                return 13
            if q==2:
                return 15
            if p==2:
                return 12 + 2*w(q-1,4) + w(q-1,8)
            if q==3:
                return 5 + 14*w(p-1,3) + 2*w(p+1,3)
            return 5 + (q**2+13*q+36)/6*w(p-1,q) + (p+5)*w(q-1,p) + 2/3*w(q-1,3)*w(p-1,q) + w((p+1)*(p**2+p+1),q) + w(p+1,q) + 2*w(q-1,p**2) + w(q-1,p**3)
        if a==b==2:            # p^2q^2, p < q
            p,q = l[0][0],l[1][0]
            if p==2:
                return 14 if q==3 else 12+4*w(q-1,4)
            return 4 + (p**2+p+4)/2*w(q-1,p**2) + (p+6)*w(q-1,p) + 2*w(q+1,p) + w(q+1,p**2)
            
        return -1
    if len(l) == 3:
        p,q,r = (l[i][0] for i in range(3))
        if all(l[i][1] == 1 for i in range(3)): # square free order
            t = ((q-1)%p == 0)*4 + ((r-1)%p == 0)*2 + ((r-1)%q == 0)

            return [1,2,2,4,2,3,p+2,p+4][t]
        if sorted(f.values()) == [1,1,2]: # p**2*q*r, q < r
            if f[q] == 2:
                p,q=q,p
            elif f[r] == 2:
                p,q,r = r,p,q
                
            if p==2 and q==3 and r==5:
                return 13
            if q==2:
                return 10 + (2*r+7)*w(p-1,r) + 3*w(p+1,r) + 6*w(r-1,p) + 2*w(r-1,p**2)
            return 2 + p*(p-1)*w(q-1,p**2)*w(r-1,p**2) + \
                   (p-1)*(w(q-1,p**2)*w(r-1,p) + w(r-1,p**2)*w(q-1,p) + 2*w(r-1,p)**w(q-1,p)) + \
                   (q-1)*(q+4)/2*w(p-1,q)*w(r-1,q) + \
                   (q-1)/2*(w(p+1,q)*w(r-1,q) + w(p-1,q) + w(p-1,q*r) + 2*w(r-1,p*q)*w(p-1,q)) + \
                   (q*r+1)/2*w(p-1,q*r) + \
                   (r+5)/2*w(p-1,r)*(1 + w(p-1,q)) + \
                   w(p**2-1,q*r) + 2*w(r-1,p*q) + w(r-1,p)*w(p-1,q) + w(r-1,p**2*q) + \
                   w(r-1,p)*w(q-1,p) + 2*w(q-1,p) + 3*w(p-1,q) + 2*w(r-1,p) + \
                   2*w(r-1,q) + w(r-1,p**2) + w(q-1,p**2) + w(p+1,r) + w(p+1,q)
        return -1
    if all(p == 1 for p in f.values()):     # square free order, Hölder's formula
        from itertools import product
        primes = set(f.keys())

        def c(p,primes):
            count = 0
            for q in primes:
                count += w(q-1,p)
            return count
        
        count = 0
        for comb in product(*[[0,1]]*len(primes)): # combinations of all primes to compute divisors
            leftprimes = {p for i,p in enumerate(primes) if comb[i]}
            m = reduce(lambda a,b:a*b,leftprimes,1)
            
            prod = 1
            for p in primes-leftprimes:
                prod *= ((p**c(p,leftprimes)-1)/(p-1))

            count += prod
        
        return count
    return -1

def count_non_abelian_groups(n):
    count = count_groups(n)
    if count == -1:
        return -1
    else:
        return count-count_abelian_groups(n)

class RootsUnity():
    """
        root of unity e^(2ipik/n)
    """
    def __init__(self, n, k):
        self.__n = n
        self.__k = k
        self.__reduce()

    def __mul__(self, other):
        n = self.__n * other.__n
        k = self.__k*other.__n + other.__k*self.__n
        
        return RootsUnity(n,k)

    def __reduce(self):
        self.__k %= self.__n
        g = gcd(self.__n,self.__k)
        self.__n //= g
        self.__k //= g

    def conjugate(self):
        return RootsUnity(self.__n, self.__n - self.__k)
    
    def inverse(self):
        return self.conjugate()

    def negate(self):
        n = self.__n*(1+ (self.__n%2 == 1))
        k = self.__k*(1+ (self.__n%2 == 1))
        return RootsUnity(n,k+n//2)

    def __str__(self):
        if self.__k == 0:
            return "1"
        if self.__n == 2:
            return "-1"
        if self.__n == 4:
            return "i" if self.__k == 1 else "-i"
        
        return "ζ({},{})".format(self.__n,self.__k)

    def __repr__(self):
        if self.__k == 0:
            return "1"
        if self.__n == 2*self.__k:
            return "-1"
        if self.__n == 4:
            return "i" if self.__k == 1 else "-i"
        
        return "ζ({},{})".format(self.__n,self.__k)

class CharacterTable():
    def __init__(self,G):
        self.__G = G
        Cl = sorted(G.conjugacyClassesSummary().items())
        self.__reprs = [G.__Cl[i][1] for i in range(len(Cl))]
        self.__size = [G.__Cl[i][0] for i in range(len(Cl))]
        self.__order = [G.order(g) for g in self.__reprs]

    def __compute(self):
        if self.isAbelian():
            o = self.orders(True)
        Ab = self.__G.abelianization
    

def kronecker(a, b):
    return [[i*j for i in k for j in b[l]] for k in a for l in range(len(b))]

class Subset():
    def __init__(self, G, H):
        e = list(H)
        self.element = lambda k: e[k]
        self.card = len(H)
        # This returns an element of G that cannot be converted back to an element of H since we don't know of H is closed under the operation of G
        self.op = lambda g, h: G.op(self.element(g), self.element(h))
        self.subgroup = None

if __name__ == "__main__":
    from groups import *
    from testraster import saveImage

##    G = Cyclic(2)**3
##    A = Aut2(G)
##    A.generators = {128,129,130}
##    AA = Aut2(A)
    
