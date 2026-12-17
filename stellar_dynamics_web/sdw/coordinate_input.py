"""Parse the query form's degree or sexagesimal ICRS coordinates."""
import math
import re
import unicodedata

from astropy.coordinates import Angle


def _angle(value,axis):
    text=unicodedata.normalize("NFKC",str(value)).strip().replace("−","-")
    if not text:
        raise ValueError(f"{axis} 不能为空")
    parts=[part.strip() for part in text.split(":")] if ":" in text else text.split()
    if len(parts)==1:
        try:
            degrees=float(text)
        except ValueError as exc:
            raise ValueError(f"{axis} 请输入十进制度，或用冒号/空格分隔时分秒或度分秒") from exc
    else:
        unit="hourangle" if axis=="RA" else "deg"
        example="12:19:35.934 或 12 19 35.934" if axis=="RA" else "-12:19:35.934 或 -12 19 35.934"
        if (len(parts) not in {2,3} or not re.fullmatch(r"[+-]?\d+",parts[0]) or
                any(not re.fullmatch(r"(?:\d+(?:\.\d*)?|\.\d+)",part) for part in parts[1:]) or
                len(parts)==3 and not re.fullmatch(r"\d+",parts[1])):
            raise ValueError(f"{axis} 分段格式无效；例如 {example}，秒可省略")
        if any(not 0<=float(part)<60 for part in parts[1:]):
            raise ValueError(f"{axis} 的分、秒必须满足 0≤数值<60")
        first=float(parts[0])
        if axis=="RA" and not 0<=first<24:
            raise ValueError("RA 时角必须满足 0≤时<24")
        if axis=="Dec" and abs(first)>90:
            raise ValueError("Dec 必须在 −90° 至 +90° 之间")
        degrees=float(Angle(":".join(parts),unit=unit).degree)
    if not math.isfinite(degrees):
        raise ValueError(f"{axis} 必须是有限数值")
    if axis=="RA" and not 0<=degrees<360:
        raise ValueError("RA 必须满足 0≤角度<360°（时角为 0≤时<24）")
    if axis=="Dec" and not -90<=degrees<=90:
        raise ValueError("Dec 必须在 −90° 至 +90° 之间")
    return degrees


def parse_coordinates(ra,dec):
    """Single numbers are degrees; separated RA is hours, Dec is degrees."""
    return _angle(ra,"RA"),_angle(dec,"Dec")
