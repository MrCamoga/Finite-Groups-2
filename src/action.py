from groups import Symmetric, Homomorphism

class GroupAction():
    """
        G group
        X set acted upon by G
        genimg = {gen:[permutation on X]}

        e.g.

        G = Dihedral(4)
        X = [0,1,2,3]
        genimg = {1:[3,0,1,2],4:[1,0,3,2]} # 1 = 90º rotation, 4 = horizontal reflection
    
    """
    def __init__(self,G, X, genimg):
        self._S = Symmetric(len(X))
        self._genimg = genimg
        self._f = Homomorphism(G,self._S,{g:self._S.index(f) for g,f in genimg.items()})
        self.X = X
        self.G = G

    def __getitem__(self,g):
        return self._S[self._f[g]]

    def __call__(self,g):
        return lambda x: self[g][x]

    def op(self,g,x):
        return self._S[self._f[g]][x]

    def orbit(self,x):
        return {self.op(g,x) for g in range(len(self.G))}

    def orbits(self):
        elements = set(self.X)
        partition = []
        while len(elements) > 0:
            x = elements.pop()
            orbit = self.orbit(x)
            elements -= orbit
            partition.append(orbit)
        return partition

    def stabilizer(self,x):
        return {g for g in range(len(self.G)) if self.op(g,x) == x}

    def isTransitive(self):
        return len(self.orbit(0)) == len(self.X)

    def isFaithful(self):
        return self._f.isInjective()

    def __repr__(self):
        return "GroupAction(" + repr(self.G) + "," + repr(self.X) + "," + repr(self._genimg) +  ")"
