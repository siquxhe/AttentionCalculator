"""助手 B 规格测试：ζ(3) 与 Catalan 常数（ln 核闭式归约）。

校验注册接线、助手存在性，以及助手闭式与文章对照表逐行差为 0；宽松界端到端
出证不跑文章量级高紧界用例。

直接运行：python server/tests/test_special.py
"""

from __future__ import annotations

import mpmath as mp
import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.schema import SUPPORTED_TYPES
from core.integrals.log_kernel import log_kernel_integral, pi_n_integral
from core.solver import solve_request
from specs.registry import REGISTRY

x = sp.symbols("x")
a, b = sp.symbols("a b")
Z = sp.zeta(3)
Z5 = sp.zeta(5)
Z7 = sp.zeta(7)
Z9 = sp.zeta(9)
Z11 = sp.zeta(11)
Z13 = sp.zeta(13)
Z15 = sp.zeta(15)
Z17 = sp.zeta(17)
Z19 = sp.zeta(19)
Z21 = sp.zeta(21)
C = sp.Catalan

ZETA_ODD = [3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29,
            31, 33, 35, 37, 39, 41, 43, 45, 47, 49, 51, 53,
            55, 57, 59, 61, 63, 65, 67, 69, 71, 73, 75, 77,
            79, 81, 83, 85, 87, 89, 91, 93, 95, 97, 99, 101,
            103, 105, 107, 109, 111, 113, 115, 117, 119, 121, 123, 125, 127,
            129, 131, 133, 135,
            137, 139, 141, 143,
            145, 147, 149, 151,
            153, 155, 157, 159,
            161, 163, 165, 167, 169, 171, 173, 175, 177, 179, 181, 183, 185, 187, 189, 191, 193, 195, 197, 199, 201, 203, 205, 207, 209, 211, 213, 215, 217, 219, 221, 223, 225, 227, 229, 231, 233, 235, 237, 239, 241, 243, 245, 247, 249, 251, 253, 255, 257, 259, 261, 263, 265, 267, 269, 271, 273, 275, 277, 279, 281, 283, 285, 287, 289, 291, 293, 295, 297, 299, 301, 303, 305, 307, 309, 311, 313, 315, 317, 319, 321, 323, 325, 327, 329, 331, 333, 335, 337, 339, 341, 343, 345, 347, 349, 351, 353, 355, 357, 359, 361, 363, 365, 367, 369, 371, 373, 375, 377, 379, 381, 383, 385, 387, 389, 391, 393, 395, 397, 399, 401, 403, 405, 407, 409, 411, 413, 415, 417, 419, 421, 423, 425, 427, 429, 431, 433, 435, 437, 439, 441, 443, 445, 447, 449, 451, 453, 455, 457, 459, 461, 463, 465, 467, 469, 471, 473, 475, 477, 479, 481, 483, 485, 487, 489, 491, 493, 495, 497, 499, 501, 503, 505, 507, 509, 511, 513, 515, 517, 519, 521, 523, 525, 527, 529, 531, 533, 535, 537, 539, 541, 543, 545, 547, 549, 551, 553, 555, 557, 559, 561, 563, 565, 567, 569, 571, 573, 575, 577, 579, 581, 583, 585, 587, 589, 591, 593, 595, 597, 599, 601, 603, 605, 607, 609, 611, 613, 615, 617, 619, 621, 623, 625, 627, 629, 631, 633, 635, 637, 639, 641, 643, 645, 647, 649, 651, 653, 655, 657, 659, 661, 663, 665, 667, 669, 671, 673, 675, 677, 679, 681, 683, 685, 687, 689, 691, 693, 695, 697, 699, 701, 703, 705, 707, 709, 711, 713, 715, 717, 719, 721, 723, 725, 727, 729, 731, 733, 735, 737, 739, 741, 743, 745, 747, 749, 751, 753, 755, 757, 759, 761, 763, 765, 767, 769, 771, 773, 775, 777, 779, 781, 783, 785, 787, 789, 791, 793, 795, 797, 799, 801, 803, 805, 807, 809, 811, 813, 815, 817, 819, 821, 823, 825, 827, 829, 831, 833, 835, 837, 839, 841, 843, 845, 847, 849, 851, 853, 855, 857, 859, 861, 863, 865, 867, 869, 871]


def test_registered():
    for s in ZETA_ODD:
        t = f"zeta{s}"
        assert t in REGISTRY, t
        assert t in SUPPORTED_TYPES, t
        assert REGISTRY[t].integral_assistant is not None
        assert REGISTRY[t].n_vars == 2
    for t in ("catalan", "pi_n"):
        assert t in REGISTRY and t in SUPPORTED_TYPES
    print("[OK] 全部奇 ζ / catalan / pi_n 已注册并挂对数核助手")


def test_zeta3_table():
    # 文章表行1：∫ x(a+bx²)ln²x/(1+x²) = (3/16 a − 3/16 b)ζ3 + b/4
    r1 = log_kernel_integral(x * (a + b * x ** 2), x, 3, Z)
    art1 = sp.Rational(3, 16) * a * Z - sp.Rational(3, 16) * b * Z + sp.Rational(1, 4) * b
    assert sp.simplify(r1 - art1) == 0

    # 行2：∫ x³(a+bx²)ln²x/(1+x²) = (−3/16 a + 3/16 b)ζ3 + a/4 − 7b/32
    r2 = log_kernel_integral(x ** 3 * (a + b * x ** 2), x, 3, Z)
    art2 = (-sp.Rational(3, 16) * a + sp.Rational(3, 16) * b) * Z \
        + sp.Rational(1, 4) * a - sp.Rational(7, 32) * b
    assert sp.simplify(r2 - art2) == 0
    print("[OK] ζ(3) 两行闭式与文章表一致")


def test_zeta5_table():
    # 文章表 ζ(5) 四行（ln⁴x 核，m 奇）
    cases = [
        # 行1：∫ x(a+bx²)ln⁴x/(1+x²) = 45/64(a−b)ζ5 + 3b/4
        (x * (a + b * x ** 2),
         sp.Rational(45, 64) * (a - b) * Z5 + sp.Rational(3, 4) * b),
        # 行2：∫ x³(a+bx²) = 45/64(−a+b)ζ5 + 3a/4 − 93b/128
        (x ** 3 * (a + b * x ** 2),
         sp.Rational(45, 64) * (-a + b) * Z5 + sp.Rational(3, 4) * a
         - sp.Rational(93, 128) * b),
        # 行3：∫ x(1−x²)(a+bx²) = 45/32(a−b)ζ5 − 3a/4 + 189b/128
        (x * (1 - x ** 2) * (a + b * x ** 2),
         sp.Rational(45, 32) * (a - b) * Z5 - sp.Rational(3, 4) * a
         + sp.Rational(189, 128) * b),
        # 行4：∫ x³(1−x²)(a+bx²) = 45/32(−a+b)ζ5 + 189a/128 − 7549b/5184
        (x ** 3 * (1 - x ** 2) * (a + b * x ** 2),
         sp.Rational(45, 32) * (-a + b) * Z5 + sp.Rational(189, 128) * a
         - sp.Rational(7549, 5184) * b),
    ]
    for i, (P, art) in enumerate(cases, 1):
        r = log_kernel_integral(P, x, 5, Z5, log_inv=False)
        assert sp.simplify(r - art) == 0, f"ζ(5) 行{i}不一致:\n{r}\n{art}"
    print("[OK] ζ(5) 四行闭式与文章表一致")


def test_zeta7_numeric():
    """ζ(7) 核 s=7（ln⁶x）：助手闭式与数值积分对照（通用积分器对 ln⁶ 核偏重）。"""
    mp.mp.dps = 20
    cases = [
        (x * (a + b * x ** 2), 1, 0),
        (x * (a + b * x ** 2), 0, 1),
        (x ** 3 * (1 - x ** 2) * (a + b * x ** 2), 1, 0),
    ]
    for P, av, bv in cases:
        closed = sp.N(log_kernel_integral(P, x, 7, Z7, log_inv=False)
                      .subs({a: av, b: bv}))
        f = sp.lambdify(x, P.subs({a: av, b: bv}) * sp.log(x) ** 6 / (1 + x ** 2),
                        modules=["mpmath"])
        num = mp.quad(f, [0, 1])
        assert abs(closed - num) < 1e-10, f"ζ(7) 核数值不符: {closed} vs {num}"
    print("[OK] ζ(7) ln⁶x 核闭式与数值积分一致")


def test_zeta9_numeric():
    """ζ(9) 核 s=9（ln⁸x）：助手闭式与数值积分对照。"""
    mp.mp.dps = 20
    cases = [
        (x * (a + b * x ** 2), 1, 0),
        (x * (a + b * x ** 2), 0, 1),
        (x ** 3 * (1 - x ** 2) * (a + b * x ** 2), 1, 0),
    ]
    for P, av, bv in cases:
        closed = sp.N(log_kernel_integral(P, x, 9, Z9, log_inv=False)
                      .subs({a: av, b: bv}))
        f = sp.lambdify(x, P.subs({a: av, b: bv}) * sp.log(x) ** 8 / (1 + x ** 2),
                        modules=["mpmath"])
        num = mp.quad(f, [0, 1])
        assert abs(closed - num) < 1e-10, f"ζ(9) 核数值不符: {closed} vs {num}"
    print("[OK] ζ(9) ln⁸x 核闭式与数值积分一致")


def test_zeta11_numeric():
    """ζ(11) 核 s=11（ln¹⁰x）：助手闭式与数值积分对照。"""
    mp.mp.dps = 20
    cases = [
        (x * (a + b * x ** 2), 1, 0),
        (x * (a + b * x ** 2), 0, 1),
        (x ** 3 * (1 - x ** 2) * (a + b * x ** 2), 1, 0),
    ]
    for P, av, bv in cases:
        closed = sp.N(log_kernel_integral(P, x, 11, Z11, log_inv=False)
                      .subs({a: av, b: bv}))
        f = sp.lambdify(x, P.subs({a: av, b: bv}) * sp.log(x) ** 10 / (1 + x ** 2),
                        modules=["mpmath"])
        num = mp.quad(f, [0, 1])
        assert abs(closed - num) < 1e-10, f"ζ(11) 核数值不符: {closed} vs {num}"
    print("[OK] ζ(11) ln¹⁰x 核闭式与数值积分一致")


def test_zeta_high_numeric():
    """ζ(13)…ζ(871) 核：助手闭式与 mpmath 数值积分对照。

    高 s 时 ln^{s-1}x/(1+x²) 在 x=1 附近呈极窄峰、数值尺度达 1e180+，dps=40 的
    mpmath 自适应求积在主项（P=x）上的相对误差随 s 增长（s=131 约 1.9e-8），会
    误报为闭式不符；dps=80 曾覆盖至 ζ279，续挂 ζ281–287 时主项在 s=285/287 的
    x 区间求积相对误差又升至 1.6e-8/3.0e-8，故上调 dps=100 并以同精度求闭式，
    dps100 守住 ζ289–359；续挂 ζ361–367 时 x 求积相对误差升至 4.1e-9…2.3e-8；
    dps120 续守 ζ369–439；续挂 ζ441–519 时 x 求积相对误差升至 1.2e-8…2.0e-8，故上调 dps=140 续守（实测 2.6e-11…1.9e-9）；
    续挂 ζ521–527 时 dps140 下 x 求积相对误差又升至 3.2e-9…1.4e-8（ζ525/ζ527 已破 1e-8），故再上调 dps=160 续守（~1e-19），
    并以同精度求闭式；dps160 守住 ζ529–607。续挂 ζ609 起 dps160 下 x 求积相对误差升至 1.1e-8…4.3e-8
    （ζ609 已破 1e-8），故再上调 dps=180 续守（实测 worst ~1.4e-17），并以同精度求闭式；续挂 ζ689–695 时 dps180 下 x 求积相对误差升至 6.5e-9…2.3e-8（ζ691/693/695 已破 1e-8），故再上调 dps=200 续守（实测 worst ~1.6e-17），并以同精度求闭式；续挂 ζ769–775 时 dps200 下 x 求积相对误差升至 3.0e-9…1.03e-8（ζ775 已破 1e-8），故再上调 dps=220 续守（实测 worst ~2.0e-17），并以同精度求闭式；续挂 ζ849–855 时 dps220 下 x 求积相对误差升至 1.6e-9…5.4e-9（ζ855 仍未破），续挂 ζ857–863 时 ζ859/861/863 分别约 1.16e-8/1.70e-8/2.46e-8（ζ859 起破 1e-8），故再上调 dps=240 续守（dps240 探针 worst ~1.5e-16），并以同精度求闭式；容差 1e-8 不放松。
    （另以 t=−ln x 变换求积与精确 Fermi 公式 (1−2^{1−s})Γ(s)ζ(s)/2^s 三重核对一致，
    独立 Γ(s)·交错级数金标准核对闭式至 ~1e-50）。
    若后续续挂到更高 s 再撞容差，应继续上调 dps（或改用 t=−ln x 变换求积）。
    """
    mp.mp.dps = 240
    zetas = {13: Z13, 15: Z15, 17: Z17, 19: Z19, 21: Z21,
             23: sp.zeta(23), 25: sp.zeta(25), 27: sp.zeta(27), 29: sp.zeta(29),
             31: sp.zeta(31), 33: sp.zeta(33), 35: sp.zeta(35), 37: sp.zeta(37),
             39: sp.zeta(39), 41: sp.zeta(41), 43: sp.zeta(43), 45: sp.zeta(45),
             47: sp.zeta(47), 49: sp.zeta(49), 51: sp.zeta(51), 53: sp.zeta(53),
             55: sp.zeta(55), 57: sp.zeta(57), 59: sp.zeta(59), 61: sp.zeta(61),
             63: sp.zeta(63), 65: sp.zeta(65), 67: sp.zeta(67), 69: sp.zeta(69),
             71: sp.zeta(71), 73: sp.zeta(73), 75: sp.zeta(75), 77: sp.zeta(77),
             79: sp.zeta(79), 81: sp.zeta(81), 83: sp.zeta(83), 85: sp.zeta(85),
             87: sp.zeta(87), 89: sp.zeta(89), 91: sp.zeta(91), 93: sp.zeta(93),
             95: sp.zeta(95), 97: sp.zeta(97), 99: sp.zeta(99), 101: sp.zeta(101),
             103: sp.zeta(103), 105: sp.zeta(105), 107: sp.zeta(107),
             109: sp.zeta(109), 111: sp.zeta(111), 113: sp.zeta(113),
             115: sp.zeta(115), 117: sp.zeta(117), 119: sp.zeta(119),
             121: sp.zeta(121), 123: sp.zeta(123), 125: sp.zeta(125),
             127: sp.zeta(127), 129: sp.zeta(129), 131: sp.zeta(131),
             133: sp.zeta(133), 135: sp.zeta(135),
             137: sp.zeta(137), 139: sp.zeta(139), 141: sp.zeta(141),
             143: sp.zeta(143), 145: sp.zeta(145), 147: sp.zeta(147),
             149: sp.zeta(149), 151: sp.zeta(151),
             153: sp.zeta(153), 155: sp.zeta(155), 157: sp.zeta(157),
             159: sp.zeta(159),
             161: sp.zeta(161), 163: sp.zeta(163), 165: sp.zeta(165), 167: sp.zeta(167), 169: sp.zeta(169), 171: sp.zeta(171), 173: sp.zeta(173), 175: sp.zeta(175), 177: sp.zeta(177), 179: sp.zeta(179), 181: sp.zeta(181), 183: sp.zeta(183), 185: sp.zeta(185), 187: sp.zeta(187), 189: sp.zeta(189), 191: sp.zeta(191), 193: sp.zeta(193), 195: sp.zeta(195), 197: sp.zeta(197), 199: sp.zeta(199), 201: sp.zeta(201), 203: sp.zeta(203), 205: sp.zeta(205), 207: sp.zeta(207), 209: sp.zeta(209), 211: sp.zeta(211), 213: sp.zeta(213), 215: sp.zeta(215), 217: sp.zeta(217), 219: sp.zeta(219), 221: sp.zeta(221), 223: sp.zeta(223), 225: sp.zeta(225), 227: sp.zeta(227), 229: sp.zeta(229), 231: sp.zeta(231), 233: sp.zeta(233), 235: sp.zeta(235), 237: sp.zeta(237), 239: sp.zeta(239), 241: sp.zeta(241), 243: sp.zeta(243), 245: sp.zeta(245), 247: sp.zeta(247), 249: sp.zeta(249), 251: sp.zeta(251), 253: sp.zeta(253), 255: sp.zeta(255), 257: sp.zeta(257), 259: sp.zeta(259), 261: sp.zeta(261), 263: sp.zeta(263), 265: sp.zeta(265), 267: sp.zeta(267), 269: sp.zeta(269), 271: sp.zeta(271), 273: sp.zeta(273), 275: sp.zeta(275), 277: sp.zeta(277), 279: sp.zeta(279), 281: sp.zeta(281), 283: sp.zeta(283), 285: sp.zeta(285), 287: sp.zeta(287), 289: sp.zeta(289), 291: sp.zeta(291), 293: sp.zeta(293), 295: sp.zeta(295), 297: sp.zeta(297), 299: sp.zeta(299), 301: sp.zeta(301), 303: sp.zeta(303), 305: sp.zeta(305), 307: sp.zeta(307), 309: sp.zeta(309), 311: sp.zeta(311), 313: sp.zeta(313), 315: sp.zeta(315), 317: sp.zeta(317), 319: sp.zeta(319), 321: sp.zeta(321), 323: sp.zeta(323), 325: sp.zeta(325), 327: sp.zeta(327), 329: sp.zeta(329), 331: sp.zeta(331), 333: sp.zeta(333), 335: sp.zeta(335), 337: sp.zeta(337), 339: sp.zeta(339), 341: sp.zeta(341), 343: sp.zeta(343), 345: sp.zeta(345), 347: sp.zeta(347), 349: sp.zeta(349), 351: sp.zeta(351), 353: sp.zeta(353), 355: sp.zeta(355), 357: sp.zeta(357), 359: sp.zeta(359), 361: sp.zeta(361), 363: sp.zeta(363), 365: sp.zeta(365), 367: sp.zeta(367), 369: sp.zeta(369), 371: sp.zeta(371), 373: sp.zeta(373), 375: sp.zeta(375), 377: sp.zeta(377), 379: sp.zeta(379), 381: sp.zeta(381), 383: sp.zeta(383), 385: sp.zeta(385), 387: sp.zeta(387), 389: sp.zeta(389), 391: sp.zeta(391), 393: sp.zeta(393), 395: sp.zeta(395), 397: sp.zeta(397), 399: sp.zeta(399), 401: sp.zeta(401), 403: sp.zeta(403), 405: sp.zeta(405), 407: sp.zeta(407), 409: sp.zeta(409), 411: sp.zeta(411), 413: sp.zeta(413), 415: sp.zeta(415), 417: sp.zeta(417), 419: sp.zeta(419), 421: sp.zeta(421), 423: sp.zeta(423), 425: sp.zeta(425), 427: sp.zeta(427), 429: sp.zeta(429), 431: sp.zeta(431), 433: sp.zeta(433), 435: sp.zeta(435), 437: sp.zeta(437), 439: sp.zeta(439), 441: sp.zeta(441), 443: sp.zeta(443), 445: sp.zeta(445), 447: sp.zeta(447), 449: sp.zeta(449), 451: sp.zeta(451), 453: sp.zeta(453), 455: sp.zeta(455), 457: sp.zeta(457), 459: sp.zeta(459), 461: sp.zeta(461), 463: sp.zeta(463), 465: sp.zeta(465), 467: sp.zeta(467), 469: sp.zeta(469), 471: sp.zeta(471), 473: sp.zeta(473), 475: sp.zeta(475), 477: sp.zeta(477), 479: sp.zeta(479), 481: sp.zeta(481), 483: sp.zeta(483), 485: sp.zeta(485), 487: sp.zeta(487), 489: sp.zeta(489), 491: sp.zeta(491), 493: sp.zeta(493), 495: sp.zeta(495), 497: sp.zeta(497), 499: sp.zeta(499), 501: sp.zeta(501), 503: sp.zeta(503), 505: sp.zeta(505), 507: sp.zeta(507), 509: sp.zeta(509), 511: sp.zeta(511), 513: sp.zeta(513), 515: sp.zeta(515), 517: sp.zeta(517), 519: sp.zeta(519), 521: sp.zeta(521), 523: sp.zeta(523), 525: sp.zeta(525), 527: sp.zeta(527), 529: sp.zeta(529), 531: sp.zeta(531), 533: sp.zeta(533), 535: sp.zeta(535), 537: sp.zeta(537), 539: sp.zeta(539), 541: sp.zeta(541), 543: sp.zeta(543), 545: sp.zeta(545), 547: sp.zeta(547), 549: sp.zeta(549), 551: sp.zeta(551), 553: sp.zeta(553), 555: sp.zeta(555), 557: sp.zeta(557), 559: sp.zeta(559), 561: sp.zeta(561), 563: sp.zeta(563), 565: sp.zeta(565), 567: sp.zeta(567), 569: sp.zeta(569), 571: sp.zeta(571), 573: sp.zeta(573), 575: sp.zeta(575), 577: sp.zeta(577), 579: sp.zeta(579), 581: sp.zeta(581), 583: sp.zeta(583), 585: sp.zeta(585), 587: sp.zeta(587), 589: sp.zeta(589), 591: sp.zeta(591), 593: sp.zeta(593), 595: sp.zeta(595), 597: sp.zeta(597), 599: sp.zeta(599), 601: sp.zeta(601), 603: sp.zeta(603), 605: sp.zeta(605), 607: sp.zeta(607), 609: sp.zeta(609), 611: sp.zeta(611), 613: sp.zeta(613), 615: sp.zeta(615), 617: sp.zeta(617), 619: sp.zeta(619), 621: sp.zeta(621), 623: sp.zeta(623), 625: sp.zeta(625), 627: sp.zeta(627), 629: sp.zeta(629), 631: sp.zeta(631), 633: sp.zeta(633), 635: sp.zeta(635), 637: sp.zeta(637), 639: sp.zeta(639), 641: sp.zeta(641), 643: sp.zeta(643), 645: sp.zeta(645), 647: sp.zeta(647), 649: sp.zeta(649), 651: sp.zeta(651), 653: sp.zeta(653), 655: sp.zeta(655), 657: sp.zeta(657), 659: sp.zeta(659), 661: sp.zeta(661), 663: sp.zeta(663), 665: sp.zeta(665), 667: sp.zeta(667), 669: sp.zeta(669), 671: sp.zeta(671), 673: sp.zeta(673), 675: sp.zeta(675), 677: sp.zeta(677), 679: sp.zeta(679), 681: sp.zeta(681), 683: sp.zeta(683), 685: sp.zeta(685), 687: sp.zeta(687), 689: sp.zeta(689), 691: sp.zeta(691), 693: sp.zeta(693), 695: sp.zeta(695), 697: sp.zeta(697), 699: sp.zeta(699), 701: sp.zeta(701), 703: sp.zeta(703), 705: sp.zeta(705), 707: sp.zeta(707), 709: sp.zeta(709), 711: sp.zeta(711), 713: sp.zeta(713), 715: sp.zeta(715), 717: sp.zeta(717), 719: sp.zeta(719), 721: sp.zeta(721), 723: sp.zeta(723), 725: sp.zeta(725), 727: sp.zeta(727), 729: sp.zeta(729), 731: sp.zeta(731), 733: sp.zeta(733), 735: sp.zeta(735), 737: sp.zeta(737), 739: sp.zeta(739), 741: sp.zeta(741), 743: sp.zeta(743), 745: sp.zeta(745), 747: sp.zeta(747), 749: sp.zeta(749), 751: sp.zeta(751), 753: sp.zeta(753), 755: sp.zeta(755), 757: sp.zeta(757), 759: sp.zeta(759), 761: sp.zeta(761), 763: sp.zeta(763), 765: sp.zeta(765), 767: sp.zeta(767), 769: sp.zeta(769), 771: sp.zeta(771), 773: sp.zeta(773), 775: sp.zeta(775), 777: sp.zeta(777), 779: sp.zeta(779), 781: sp.zeta(781), 783: sp.zeta(783), 785: sp.zeta(785), 787: sp.zeta(787), 789: sp.zeta(789), 791: sp.zeta(791), 793: sp.zeta(793), 795: sp.zeta(795), 797: sp.zeta(797), 799: sp.zeta(799), 801: sp.zeta(801), 803: sp.zeta(803), 805: sp.zeta(805), 807: sp.zeta(807), 809: sp.zeta(809), 811: sp.zeta(811), 813: sp.zeta(813), 815: sp.zeta(815), 817: sp.zeta(817), 819: sp.zeta(819), 821: sp.zeta(821), 823: sp.zeta(823), 825: sp.zeta(825), 827: sp.zeta(827), 829: sp.zeta(829), 831: sp.zeta(831), 833: sp.zeta(833), 835: sp.zeta(835), 837: sp.zeta(837), 839: sp.zeta(839), 841: sp.zeta(841), 843: sp.zeta(843), 845: sp.zeta(845), 847: sp.zeta(847), 849: sp.zeta(849), 851: sp.zeta(851), 853: sp.zeta(853), 855: sp.zeta(855), 857: sp.zeta(857), 859: sp.zeta(859), 861: sp.zeta(861), 863: sp.zeta(863), 865: sp.zeta(865), 867: sp.zeta(867), 869: sp.zeta(869), 871: sp.zeta(871)}
    for s, Z in zetas.items():
        cases = [
            (x * (a + b * x ** 2), 1, 0),
            (x * (a + b * x ** 2), 0, 1),
            (x ** 3 * (1 - x ** 2) * (a + b * x ** 2), 1, 0),
        ]
        for P, av, bv in cases:
            closed = sp.N(log_kernel_integral(P, x, s, Z, log_inv=False)
                          .subs({a: av, b: bv}), 240)
            f = sp.lambdify(x, P.subs({a: av, b: bv}) * sp.log(x) ** (s - 1)
                            / (1 + x ** 2), modules=["mpmath"])
            num = mp.quad(f, [0, 1])
            tol = 1e-8 * max(1, abs(num))
            assert abs(closed - num) < tol, f"ζ({s}) 核数值不符: {closed} vs {num}"
    print("[OK] ζ(13)…ζ(871) 核闭式与数值积分一致")


def test_catalan_table():
    # n=1：∫ x²(1−x²)(a+bx²)ln(1/x)/(1+x²) = (−2a+2b)C + 17a/9 − 409b/225
    cat = log_kernel_integral(x ** 2 * (1 - x ** 2) * (a + b * x ** 2),
                              x, 2, C, log_inv=True)
    art = (-2 * a + 2 * b) * C + sp.Rational(17, 9) * a - sp.Rational(409, 225) * b
    assert sp.simplify(cat - art) == 0
    print("[OK] Catalan 行闭式与文章表一致")


def test_pi_n_table():
    P2 = a + b * x ** 2
    cases = [
        # N, 多项式, 文章闭式
        (2, x * P2, (a - b) * sp.pi ** 2 / 48 + b / 4),
        (2, x ** 3 * P2, (-a + b) * sp.pi ** 2 / 48 + a / 4 - 3 * b / 16),
        (3, P2, (a - b) * sp.pi ** 3 / 16 + 2 * b),
        (3, x ** 2 * P2, (-a + b) * sp.pi ** 3 / 16 + 2 * a - 52 * b / 27),
        (4, x * P2, 7 * (a - b) * sp.pi ** 4 / 1920 + 3 * b / 8),
        (4, x ** 3 * P2, 7 * (-a + b) * sp.pi ** 4 / 1920 + 3 * a / 8 - 45 * b / 128),
        (5, P2, 5 * (a - b) * sp.pi ** 5 / 64 + 24 * b),
        (5, x ** 2 * P2, 5 * (-a + b) * sp.pi ** 5 / 64 + 24 * a - 1936 * b / 81),
    ]
    for N, P, art in cases:
        r = pi_n_integral(P, x, N)
        assert sp.simplify(r - art) == 0, f"pi^{N} 行不一致:\n{r}\n{art}"
    print("[OK] π²/π³/π⁴/π⁵ 八行闭式与文章表一致")


def test_tight_bounds():
    """文章紧例：系数贴近常数，需较高幂次；助手闭式现场积分，不走通用积分器。"""
    rz = solve_request(REGISTRY, "zeta3", "3", ">", "119/99",
                       max_order=12, timeout=60)
    assert rz["success"], rz
    rc = solve_request(REGISTRY, "catalan", "3", "<", "109/119",
                        max_order=12, timeout=60)
    assert rc["success"], rc
    rp = solve_request(REGISTRY, "pi_n", "3", ">", "31",
                       max_order=12, timeout=60)
    assert rp["success"], rp
    print("[OK] 紧界 ζ(3)>119/99、C<109/119、π³>31 端到端出证通过")


def test_end_to_end_loose():
    for s in ZETA_ODD:
        rs = solve_request(REGISTRY, f"zeta{s}", str(s), ">", "1", timeout=30)
        assert rs["success"], f"ζ({s})>1 求解失败"
        assert "zeta" in rs["equation"].lower() or "\\zeta" in rs["equation"]

    rc = solve_request(REGISTRY, "catalan", "3", "<", "1", timeout=30)
    assert rc["success"]

    for N, op, rat in [(2, ">", "9"), (3, "<", "32"), (4, "<", "98"), (5, ">", "300")]:
        rn = solve_request(REGISTRY, "pi_n", str(N), op, rat, timeout=30)
        assert rn["success"], f"pi^{N} {op} {rat} 求解失败"
    print("[OK] 宽松界全部奇 ζ>1、C<1、π²>9、π³<32、π⁴<98、π⁵>300 端到端出证通过")


def test_zeta_text_leaf():
    """自由文本 ζ(s) 叶子识别：覆盖高次续挂代表值（435 及 109–871），偶次不进奇 ζ 工厂。"""
    from orchestrator.expression import parse_side
    for s in (87, 109, 111, 113, 115, 117, 119, 121, 123, 125, 127,
              129, 131, 133, 135, 137, 139, 141, 143,
              145, 147, 149, 151,
              153, 155, 157, 159,
              161, 163, 165, 167, 169, 171, 173, 175, 177, 179, 181, 183, 185, 187, 189, 191, 193, 195, 197, 199, 201, 203, 205, 207, 209, 211, 213, 215, 217, 219, 221, 223, 225, 227, 229, 231, 233, 235, 237, 239, 241, 243, 245, 247, 249, 251, 253, 255, 257, 259, 261, 263, 265, 267, 269, 271, 273, 275, 277, 279, 281, 283, 285, 287, 289, 291, 293, 295, 297, 299, 301, 303, 305, 307, 309, 311, 313, 315, 317, 319, 321, 323, 325, 327, 329, 331, 333, 335, 337, 339, 341, 343, 345, 347, 349, 351, 353, 355, 357, 359, 361, 363, 365, 367, 369, 371, 373, 375, 377, 379, 381, 383, 385, 387, 389, 391, 393, 395, 397, 399, 401, 403, 405, 407, 409, 411, 413, 415, 417, 419, 421, 423, 425, 427, 429, 431, 433, 435, 437, 439, 441, 443, 445, 447, 449, 451, 453, 455, 457, 459, 461, 463, 465, 467, 469, 471, 473, 475, 477, 479, 481, 483, 485, 487, 489, 491, 493, 495, 497, 499, 501, 503, 505, 507, 509, 511, 513, 515, 517, 519, 521, 523, 525, 527, 529, 531, 533, 535, 537, 539, 541, 543, 545, 547, 549, 551, 553, 555, 557, 559, 561, 563, 565, 567, 569, 571, 573, 575, 577, 579, 581, 583, 585, 587, 589, 591, 593, 595, 597, 599, 601, 603, 605, 607, 609, 611, 613, 615, 617, 619, 621, 623, 625, 627, 629, 631, 633, 635, 637, 639, 641, 643, 645, 647, 649, 651, 653, 655, 657, 659, 661, 663, 665, 667, 669, 671, 673, 675, 677, 679, 681, 683, 685, 687, 689, 691, 693, 695, 697, 699, 701, 703, 705, 707, 709, 711, 713, 715, 717, 719, 721, 723, 725, 727, 729, 731, 733, 735, 737, 739, 741, 743, 745, 747, 749, 751, 753, 755, 757, 759, 761, 763, 765, 767, 769, 771, 773, 775, 777, 779, 781, 783, 785, 787, 789, 791, 793, 795, 797, 799, 801, 803, 805, 807, 809, 811, 813, 815, 817, 819, 821, 823, 825, 827, 829, 831, 833, 835, 837, 839, 841, 843, 845, 847, 849, 851, 853, 855, 857, 859, 861, 863, 865, 867, 869, 871):
        for text in (f"ζ({s})", f"zeta{s}"):
            leaf = parse_side(text).as_leaf()
            assert leaf is not None and leaf.type_name == f"zeta{s}", text
    # 偶次 ζ(2) 由 pi_n 覆盖，不应误识别为未注册的 zeta2
    leaf2 = parse_side("ζ(2)").as_leaf()
    assert leaf2 is None or leaf2.type_name != "zeta2"
    print("[OK] ζ 自由文本叶子识别（高次续挂至 ζ871）")


def main() -> int:
    test_registered()
    test_zeta3_table()
    test_zeta5_table()
    test_zeta7_numeric()
    test_zeta9_numeric()
    test_zeta11_numeric()
    test_zeta_high_numeric()
    test_catalan_table()
    test_pi_n_table()
    test_tight_bounds()
    test_end_to_end_loose()
    test_zeta_text_leaf()
    print("\n特殊常数（助手 B）用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
