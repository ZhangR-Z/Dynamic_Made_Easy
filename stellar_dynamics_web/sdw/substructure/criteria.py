"""Vectorised Kleene true/false/unresolved logic; never eval user text."""
import numpy as np

TRUE,FALSE,UNRESOLVED=np.int8(1),np.int8(0),np.int8(-1)


def logical_and(*values):
    a=np.asarray(values,dtype=np.int8)
    return np.where((a==FALSE).any(axis=0),FALSE,np.where((a==TRUE).all(axis=0),TRUE,UNRESOLVED)).astype(np.int8)


def logical_or(*values):
    a=np.asarray(values,dtype=np.int8)
    return np.where((a==TRUE).any(axis=0),TRUE,np.where((a==FALSE).all(axis=0),FALSE,UNRESOLVED)).astype(np.int8)


def polygon_contains(x,y,vertices):
    """Ray casting with explicitly included edges, including slanted edges."""
    x,y=np.asarray(x,float),np.asarray(y,float)
    inside=np.zeros(x.shape,bool);edge=inside.copy()
    vertices=np.asarray(vertices,float)
    for (a,b),(c,d) in zip(vertices,np.roll(vertices,-1,axis=0)):
        cross=(x-a)*(d-b)-(y-b)*(c-a)
        tolerance=1e-10*max(1.,abs(c-a),abs(d-b))
        edge|=(abs(cross)<=tolerance)&(x>=min(a,c)-1e-10)&(x<=max(a,c)+1e-10)&(y>=min(b,d)-1e-10)&(y<=max(b,d)+1e-10)
        if d!=b:
            inside^=((b>y)!=(d>y)) & (x<(c-a)*(y-b)/(d-b)+a)
    return (inside|edge)&np.isfinite(x)&np.isfinite(y)


def fields_required(node):
    if node["op"] in {"and","or"}:return set().union(*(fields_required(c) for c in node["args"]))
    if node["op"]=="polygon":return {node["x"],node["y"]}
    return {node["field"]}|({node["other"]} if "other" in node else set())


def evaluate_expression(node,frame):
    n=len(frame)
    def column(key):
        return np.asarray(frame[key],float) if key in frame else np.full(n,np.nan)
    op=node["op"]
    if op in {"and","or"}:
        children=[evaluate_expression(c,frame) for c in node["args"]]
        return (logical_and if op=="and" else logical_or)(*children)
    if op=="polygon":
        x,y=column(node["x"]),column(node["y"])
        finite=np.isfinite(x)&np.isfinite(y)
        hit=polygon_contains(x,y,node["vertices"])
    else:
        value=column(node["field"]);finite=np.isfinite(value)
        if op=="between":hit=(value>node["lo"])&(value<node["hi"])
        elif op=="linear_ge":
            other=column(node["other"]);finite&=np.isfinite(other)
            hit=value>=node["slope"]*other+node["intercept"]
        elif op in {"lt","gt","ge","le"}:
            fn={"lt":np.less,"gt":np.greater,"ge":np.greater_equal,"le":np.less_equal}[op]
            hit=fn(value,node["value"])
        else:raise ValueError("未支持的判据运算："+op)
    return np.where(finite,np.where(hit,TRUE,FALSE),UNRESOLVED).astype(np.int8)
