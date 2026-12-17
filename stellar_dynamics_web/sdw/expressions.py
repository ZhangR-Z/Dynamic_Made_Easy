"""Restricted, row-wise MC expressions; no Python eval/exec or object access.

Arithmetic always uses stored field values. Only direct E is divided by 1e5
for display; expressions, including E-30*jphi, are never rescaled.
"""
import ast
import math
import unicodedata

import numpy as np

from .fields import FIELDS

NAMESPACES={"np","numpy","math"}
CONSTANTS={"pi":np.pi,"e":np.e,"euler":np.e}
FUNCTIONS={name:getattr(np,name) for name in (
    "sqrt","cbrt","square","abs","log","log10","log2","log1p","exp","expm1",
    "sin","cos","tan","arcsin","arccos","arctan","arctan2","sinh","cosh","tanh",
    "hypot","minimum","maximum","clip","sign","floor","ceil","round","power","radians","degrees")}
ALIASES={"ln":"log","asin":"arcsin","acos":"arccos","atan":"arctan","atan2":"arctan2",
         "fabs":"abs","absolute":"abs","pow":"power","deg2rad":"radians","rad2deg":"degrees"}
BINARY_FUNCTIONS={"arctan2","hypot","minimum","maximum","power"}
COMMAND_TABLE=[
    {"运算":"加、减、乘、除、余数","写法":"+  -  *  /  %","示例":"jphi/(jr+jz+abs(jphi))"},
    {"运算":"乘方、括号、正负号","写法":"** 或 ^；( )；+x、-x","示例":"sqrt(vx**2+vy**2+vz**2)"},
    {"运算":"平方根、立方根、平方","写法":"sqrt(x)、cbrt(x)、square(x)","示例":"sqrt(jz)"},
    {"运算":"绝对值、符号","写法":"abs(x)、sign(x)","示例":"abs(jphi)"},
    {"运算":"自然、十进制、二进制对数","写法":"log(x) / ln(x)、log10(x)、log2(x)","示例":"log10(jz)"},
    {"运算":"稳定的 log(1+x)","写法":"log1p(x)","示例":"log1p(jz)"},
    {"运算":"指数、exp(x)-1","写法":"exp(x)、expm1(x)","示例":"exp(-ec)"},
    {"运算":"三角函数（输入为弧度）","写法":"sin(x)、cos(x)、tan(x)","示例":"sin(radians(l))"},
    {"运算":"反三角函数（输出为弧度）","写法":"arcsin / asin、arccos / acos、arctan / atan、arctan2 / atan2","示例":"degrees(arctan2(vy,vx))"},
    {"运算":"双曲函数","写法":"sinh(x)、cosh(x)、tanh(x)","示例":"tanh(ec)"},
    {"运算":"平方和的平方根","写法":"hypot(x,y)","示例":"hypot(vx,vy)"},
    {"运算":"逐行较小值、较大值","写法":"minimum(x,y)、maximum(x,y)","示例":"maximum(jz,1)"},
    {"运算":"截取数值范围","写法":"clip(x,下限,上限)","示例":"clip(ec,0,1)"},
    {"运算":"向下、向上、四舍五入（偶数舍入）","写法":"floor(x)、ceil(x)、round(x[,小数位数])","示例":"round(distance,2)"},
    {"运算":"角度转换","写法":"radians / deg2rad、degrees / rad2deg","示例":"radians(l)"},
    {"运算":"常数","写法":"pi、math.pi、np.pi；math.e、np.e、euler","示例":"pi*ec"},
]


def field_plot_label(name):
    description,unit,_=FIELDS.get(name,(name,"",""))
    if name=="E":unit="10^5 (km/s)^2"
    return f"{name} · {description} [{unit}]"


class PlotExpression:
    def __init__(self,text,fields):
        self.text=unicodedata.normalize("NFKC",str(text)).strip().replace("−","-").replace("×","*").replace("÷","/").replace("^","**")
        if not self.text or len(self.text)>1000:
            raise ValueError("表达式须为 1–1000 个字符")
        try:
            self.tree=ast.parse(self.text,mode="eval")
        except (SyntaxError,RecursionError) as exc:
            raise ValueError("表达式语法错误；请检查变量名、括号和运算符") from exc
        if sum(1 for _ in ast.walk(self.tree))>200:
            raise ValueError("表达式过于复杂；最多 200 个语法节点")
        self.fields=set(fields)&set(FIELDS)
        self.aliases={}
        for field in sorted(self.fields):
            for alias in FIELDS[field][2].split(","):
                if alias and alias.isidentifier() and alias not in self.fields:
                    self.aliases[alias]=field
        self.dependencies=set()
        with np.errstate(all="ignore"):
            self._visit(self.tree.body,{field:np.empty(0) for field in self.fields},0)
        if not self.dependencies:
            raise ValueError("表达式至少需要引用一个已保存的 MC 字段")
        root=self.tree.body
        self.direct_field=self.aliases.get(root.id,root.id) if isinstance(root,ast.Name) else None
        self.raw_unit=FIELDS[self.direct_field][1] if self.direct_field in self.fields else "由表达式决定"
        self.divisor=1e5 if self.direct_field=="E" else 1.
        self.display_unit="10^5 (km/s)^2" if self.direct_field=="E" else self.raw_unit
        self.label=f"{self.text} [{self.display_unit}]" if self.direct_field in self.fields else self.text
        self.notes=["表达式按 MC 原始数值运算，结果不再缩放。"] if self.direct_field is None else []

    def _name(self,node):
        if isinstance(node,ast.Name):return node.id
        if (isinstance(node,ast.Attribute) and isinstance(node.value,ast.Name) and node.value.id in NAMESPACES
                and not node.attr.startswith("_")):
            return node.attr
        raise ValueError("只支持列名、算术和列出的数学函数；不支持任意属性或对象访问")

    @staticmethod
    def _finite_result(value,*inputs):
        mask=True
        for item in inputs:mask=np.logical_and(mask,np.isfinite(item))
        return np.where(mask,value,np.nan)

    def _visit(self,node,frame,depth):
        if depth>30:raise ValueError("表达式嵌套过深")
        visit=lambda n:self._visit(n,frame,depth+1)
        if isinstance(node,ast.Constant):
            try:finite=type(node.value) in (int,float) and math.isfinite(float(node.value))
            except OverflowError:finite=False
            if not finite:raise ValueError("只允许有限数值常量")
            return float(node.value)
        if isinstance(node,ast.Name):
            name=self.aliases.get(node.id,node.id)
            if name in self.fields:
                self.dependencies.add(name)
                return np.asarray(frame[name],dtype=float)
            if node.id in CONSTANTS:return float(CONSTANTS[node.id])
            raise ValueError(f"变量 {node.id!r} 未出现在所选分支的实际 MC 字段中；区分大小写")
        if isinstance(node,ast.Attribute):
            name=self._name(node)
            if name not in CONSTANTS:raise ValueError("仅允许命名空间中的 pi/e 常量或列出的函数调用")
            return float(CONSTANTS[name])
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,(ast.UAdd,ast.USub)):
            a=visit(node.operand)
            return np.negative(a) if isinstance(node.op,ast.USub) else a
        if isinstance(node,ast.BinOp):
            a,b=visit(node.left),visit(node.right)
            operators={ast.Add:np.add,ast.Sub:np.subtract,ast.Mult:np.multiply,ast.Div:np.divide,ast.Mod:np.remainder,ast.Pow:np.power}
            fn=operators.get(type(node.op))
            if fn is None:raise ValueError("只支持 +、-、*、/、%、**（或 ^）运算")
            if isinstance(node.op,ast.Pow) and np.ndim(b)==0 and abs(float(b))>100:
                raise ValueError("固定指数的绝对值不得超过 100")
            return self._finite_result(fn(a,b),a,b)
        if isinstance(node,ast.Call):
            name=self._name(node.func)
            name=ALIASES.get(name,name)
            if name not in FUNCTIONS or node.keywords:
                raise ValueError("函数未支持或使用了关键字参数；请查看数学运算表，仅使用位置参数")
            count=len(node.args)
            expected={3} if name=="clip" else {1,2} if name=="round" else {2} if name in BINARY_FUNCTIONS else {1}
            if count not in expected:raise ValueError(f"{name} 参数数量应为 {sorted(expected)}")
            values=[visit(n) for n in node.args]
            if name=="power":
                return self._visit(ast.BinOp(left=node.args[0],op=ast.Pow(),right=node.args[1]),frame,depth+1)
            if name=="clip" and np.ndim(values[1])==np.ndim(values[2])==0 and values[1]>values[2]:
                raise ValueError("clip 下限不得大于上限")
            if name=="round" and count==2:
                if np.ndim(values[1])!=0 or int(values[1])!=values[1] or not -12<=values[1]<=12:
                    raise ValueError("round 小数位数必须是 -12 到 12 的固定整数")
                values[1]=int(values[1])
            return self._finite_result(FUNCTIONS[name](*values),*values)
        raise ValueError("不支持索引、比较、字符串、列表、导入、赋值或任意 Python 语句")

    def evaluate(self,frame):
        missing=self.dependencies-set(frame.columns)
        if missing:raise ValueError("所选样本缺少字段："+", ".join(sorted(missing)))
        with np.errstate(all="ignore"):
            value=np.asarray(self._visit(self.tree.body,frame,0),dtype=float)
            value=np.broadcast_to(value,(len(frame),)).copy()/self.divisor
        for field in self.dependencies:
            value[~np.isfinite(np.asarray(frame[field],dtype=float))]=np.nan
        value[~np.isfinite(value)]=np.nan
        return value

    def metadata(self):
        return dict(expression=self.text,fields=sorted(self.dependencies),raw_unit=self.raw_unit,
                    field_units={field:FIELDS[field][1] for field in sorted(self.dependencies)},
                    display_unit=self.display_unit,display_divisor=self.divisor,
                    evaluation="按原始 MC 数值逐行运算；仅直接 E 除以 1e5，其他表达式不缩放",notes=self.notes)
