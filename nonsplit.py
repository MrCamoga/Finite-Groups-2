

def nonsplit(i: Homomorphism):
    from groups import Homomorphism, GroupAction, Group, Homomorphism
    from functools import reduce

    G = i.codomain()
    N = i.domain()
    assert(N.isAbelian())
    Q = G/i.image()
    p = Homomorphism(G,Q,genimg={g:Q.getCosetIndex(g) for g in G})
    s = p.section()
    si = i.inverse()
    phi = GroupAction(Q, N, genimg={q:[si(G.rightconjugate(s(q),i(n))) for n in N] for q in Q})
    c = lambda a,b: si(reduce(G.op, [s(a),s(b),G.inverse(s(Q.op(a,b)))]))
    op = lambda a,b: (x := E[a], y := E[b], Q.op(x[0],y[0])*len(N) + reduce(N.op, [c(x[0],y[0]),phi(y[0])(x[1]),y[1]]))[-1]
    E = Group(len(Q)*len(N),lambda e: (e//len(N),e%len(N)), op)
    f = Homomorphism(E,G,genimg={e:G.op(s(v[0]),i(v[1])) for e in E if (v:=E[e])})
    return E
