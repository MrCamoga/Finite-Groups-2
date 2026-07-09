Q8 = GeneralizedQuaternion(2)
N = Subgroup(Q8,gens={1}) # N = <i>
Q = Q8/N

f = Homomorphism(Q8,Q,{1:0,4:1}) # proyeccion sobre el cociente
# f = Homomorphism(Q8, Q, lambda x: Q.getCosetIndex(x))
s = f.section()

def c(a,b):
	return reduce(Q8.op, [s(a),s(b),Q8.inverse(s(Q.op(a,b)))])


def op(a,b):
    x = G[a]
    y = G[b]
    return Q.op(x[0],y[0])*len(N) + reduce(N.op, [c(x[0],y[0]),Q8.rightconjugate(s(y[0]),x[1]),y[1]])   # expresar conjugación como una acción

G = Group(len(Q)*len(N),lambda e: (e//len(N),e%len(N)), op)




G = Cyclic(4)
N = Cyclic(2)
i = Homomorphism(N,G,genimg={1:2})
Q = G/i.image()
p = Homomorphism(G,Q,genimg={g:Q.getCosetIndex(g) for g in G.generators})
s = p.section()
si = i.inverse()
def c(a,b):
    return si(reduce(G.op, [s(a),s(b),G.inverse(s(Q.op(a,b)))]))

def op(a,b):
    x = E[a]
    y = E[b]
    return Q.op(x[0],y[0])*len(N) + reduce(N.op, [c(x[0],y[0]),si(G.rightconjugate(s(y[0]),i(x[1]))),y[1]])

E = Group(len(Q)*len(N),lambda e: (e//len(N),e%len(N)), op)


## example constructing G with action and cocycle and giving the isomorphism

G = GL(2,3)
N = Cyclic(2)
i = Homomorphism(N,G,genimg={1:9})  # i: N ---> G
Q = G/i.image()
p = Homomorphism(G,Q,genimg={g:Q.getCosetIndex(g) for g in G})  # p: G ---> Q
s = p.section()
si = i.inverse()
phi = GroupAction(Q, N, genimg={q:[si(G.rightconjugate(s(q),i(n))) for n in N] for q in Q})     # Action of G/N on N
def c(a,b):
    return si(reduce(G.op, [s(a),s(b),G.inverse(s(Q.op(a,b)))]))         # cocycle

def op(a,b):
    x = E[a]
    y = E[b]
    return Q.op(x[0],y[0])*len(N) + reduce(N.op, [c(x[0],y[0]),phi(y[0])(x[1]),y[1]]) # op on QxN:      (q1*q2,c(q1,q2)*phi(q2)(n1)*n2)

E = Group(len(Q)*len(N),lambda e: (e//len(N),e%len(N)), op)
f = Homomorphism(E,G,genimg={e:G.op(s(v[0]),i(v[1])) for e in E if (v:=E[e])})  # Isomorphism from QxN to G: (q,n) ---> s(q)*i(n)
