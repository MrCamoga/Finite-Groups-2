# TODO
# Todd Coxeter
# group algorithms
# optimize g**n
# simplify relations: if 1 = aXa then it can be reduced to 1 = X

from operator import itemgetter
from functools import reduce
from itertools import accumulate

def commm(a,b,c):
    return comm(comm(a,b),c)

class FreeGroup():
    """
        Example: F,a,b = FreeGroup("ab")
    """
    def __new__(cls,generators):
        F = super().__new__(cls)
        F.__X = tuple(FreeGroupElement(F,[(i,1)]) for i in range(len(generators)))
        F.__gennames = tuple(generators)
        return (F,) + F.__X

    def generator_name(self,i):
        return self.__gennames[i]

    def generators(self):
        return self.__X

    def identity(self):
        return FreeGroupElement(self,[])

    def __truediv__(self,R):
        return Presentation(self,R) # finitely presented group

    def __repr__(self):
        return 'FreeGroup("'+ "".join(repr(g) for g in self.generators()) +'")'

class Presentation():
    def __init__(self,fg,relations):
        self.__group = fg
        self.__X = fg.generators()
        self.__R = relations
        #self.__commutinggens = [[0]*len(self.__X) for _ in self.__X]
        #print(relations)
        """for r in self.__R:
            for i,g in enumerate(self.__X):
                for j,h in enumerate(self.__X):
                    if r == g^h:
                        self.__commutinggens[i][g] = 1
                        self.__commutinggens[j][h] = 1
           """ 
        
    """
            G = <S|R>
            H = <h1,...,hn>
                hi = si1...siki
            
    """
    def ToddCoxeter(self,H:list,maxsize=10000):
        X = [g for x in self.generators() for g in (x,x**-1)] + [self.__group.identity()]
        R = [[]+[X.index(i) for i in r.unpackWord()] for r in self.relations()] # X indices for each relation
        subgroupgens = [[X.index(i) for i in h.unpackWord()] for h in H] # X indices for each subgroup gen
        
        Cx = dict()                         # action of generators (X) on cosets
        Cr = dict()                         # action of relations (R) on cosets
        Ch = list()
        numcosets = 0
        collisions = set() # store collisions (i,j)

        # initial pointers
        opened = dict() # pointers[cosetid][relid] = (start,end)

        def addCoset():
            nonlocal Cx, Cr, numcosets, opened
            Cx[numcosets] = [None]*(len(X)-1)
            Cr[numcosets] = [[numcosets]+[None]*(len(r)-1)+[numcosets] for r in R]
            opened[numcosets] = {i: (0,len(r)) for i,r in enumerate(R)}
            numcosets += 1

        """def resolveCollision():
            while len(collisions) > 0:
                i,j = collisions.pop()
                if i > j:
                    i,j=j,i
                for x,y in zip(cosets[i],cosets[j]):
                    pass
                    
                for row in cosets:
                    for k,x in enumerate(row):
                        if x == j:
                            row[k]=i # todo check new relation and propagate
        """
        
        def printCosets():
            nonlocal Cr, Cx, X, R
            print(R)
            print("\t","\t".join(repr(x) for x in X[:-1]), "\t|", "\t|".join("\t".join(repr(x) for x in itemgetter(*r)(X)) for r in R))
            for k in sorted(Cx.keys()):
                print(k,"\t","\t".join(str(x) for x in Cx[k]),"\t|","\t|".join("\t".join(str(x) for x in cr[1:]) for cr in Cr[k]))

            

        addCoset()
        Cx[0][0] = 0
        Cx[0][1] = 0
        Cx[0][2] = 0
        Cx[0][3] = 0

        changed = False
        """while True:
            changed = False
            for c in pointers.keys():
                for r,i,j in list(pointers[c]):
                    i2,j2 = i,j
                    x0 = Cx[Cr[c][r][i2]][R[r][i2]]
                    x1 = Cx[Cr[c][r][j2]][R[r][j2-1]^1]
                    if x0 != None:
                        i2+=1
                        Cr[c][r][i2] = x0
                        changed = True
                    if x1 != None and i<= j:
                        j2 -= 1
                        Cr[c][r][j2] = x1
                        changed = True
                    else: # new data
                        continue
                    printCosets()
                    pointers[c].remove((r,i,j))
                    if i2==j2 and Cr[c][r][i2] is not None:
                        continue
                    if j2 >= i2:
                        pointers[c].add((r,i2,j2))
            if not changed:
                break
        """
        printCosets()
         
                
        return opened

    def generators(self):
        return self.__X

    def relations(self):
        return self.__R

    def __call__(self,gens):
        return Subgroup(self,gens)

    def __str__(self):
        return "<"+",".join(repr(x) for x in self.__X)+" | "+" = ".join(repr(x) for x in self.__R)+" = 1>"

    def __repr__(self):
        return repr(self.__group)+"/"+repr(self.__R) # no es exactamente esto pero bueno

    def __eq__(self,X):
        return X

class Subgroup(Presentation):
    def __init__(self,group,gens):
        self.__group = group
        self.__gens = gens

class FreeGroupElement():
    def __init__(self,group,word):
        self.__group = group
        self.__word = word

    def __mul__(self,other):
        if not isinstance(other,FreeGroupElement) or (self.__group != other.__group):
            raise TypeError()
        else:
            if len(self.__word)==0:
                return other
            word = list(list(g) for g in self.__word)
            for g in other.__word:
                if len(word)!=0 and g[0] == word[-1][0]:
                    word[-1][1] += g[1]
                    if word[-1][1] == 0:
                        del(word[-1])
                else:
                    word.append(g)
            return FreeGroupElement(self.__group,word)

    def inverse(self): # TODO arreglar
        return FreeGroupElement(self.__group,self.__word[::-1])

    def identity(self):
        return FreeGroupElement(self.__group,[])

    def __eq__(self,other):
        return len((self*other**-1).__word)==0

    def __xor__(self,other):
        return self.commutator(other)
    
    def __pow__(self,other):
        if type(other)==FreeGroupElement: # conjugation
            if self==other:
                return self
            else:
                return other**-1*self*other
        res = self.identity()
        base = self
        if other == 0:
            return res
        if other < 0:
            other *= -1
            base = FreeGroupElement(self.__group,list([g[0],-g[1]] for g in reversed(self.__word)))
        
        while other > 0: # EXPONENCIACION RAPIDA o truquito para hacer a**n = [0,1]**n = [0,n] aunque exp rapida igual es suficiente
            if other&1:
                res *= base
            base *= base
            other //= 2
        return res

    def __truediv__(self,other):
        return self*other**-1

    def conjugate(self,other):
        return self**other

    def commutator(self,other):
        """
            Returns [self,other]
        """
        return self**-1*self**other

    def getWord(self):
        return self.__word

    def wordLength(self):
        return sum(abs(exp) for _,exp in self.__word)

    def unpackWord(self):
        if self.wordLength() > 10000:
            return None
        gens = self.__group.generators()
        res = []
        for g,exp in self.__word:
            sign = 1 if exp >= 0 else -1 # beware exp=0 (should not exist since the words should be reduced)
            for _ in range(abs(exp)):
                res.append(gens[g]**sign)
        return res

    def __superscript(self,k):
        if k==0 or k==1:
            return ""
        chars = "⁰¹²³⁴⁵⁶⁷⁸⁹⁻"
        res = ""
        neg = k < 0
        k = abs(k)
        while k != 0:
            k,r = divmod(k,10)
            res = chars[r]+res
        if neg:
            res = chars[-1]+res
        return res
    
    def __repr__(self):
##        reduce(lambda x,y: x+y[0]+str(y[1]), self.__word, "")
        if self==self.identity():
            return "1"
        return reduce(lambda x,y: x+self.__group.generator_name(y[0]) + self.__superscript(y[1]) if y[1] != 0 else x, self.__word, "")


