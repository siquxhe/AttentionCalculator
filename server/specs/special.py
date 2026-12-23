"""批次 C 特殊常数：奇 ζ、Catalan 常数与 π 的幂模板（助手 B 闭式归约）。

- ``zeta3``…``zeta863``：∫₀¹ x^m(1−x²)^n(a+bx²) ln^{s−1}x/(1+x²) dx
  （s=3/5/…/863 奇数），结果 ζ(s)、有理数的有理线性组合；m 取奇数。
- ``catalan``：∫₀¹ x^{2m}(1−x²)^n(a+bx²) ln(1/x)/(1+x²) dx，结果 Catalan 常数
  C、有理数的有理线性组合；
- ``pi_n``：∫₀¹ x^m(1−x²)^n(a+bx²) ln^{N−1}(1/x)/(1+x²) dx，结果 π^N、有理数的
  有理线性组合；N 偶取奇次 x 幂（η 归约），N 奇取偶次 x 幂（β 归约）。

多项式 a+bx² 在 [0,1] 恒非负等价于 a≥0、a+b≥0（一次判定）。
积分闭式由助手 B（几何级数 + Hurwitz-η / Dirichlet-β 归约）现场计算，不预置系数表。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, extract_gcd, frac, poly_latex,
                        var_pow, wrap_poly)
from core.nonnegative import check_linear
from core.solver import TypeSpec
from core.integrals.log_kernel import (make_log_assistant,
                                       make_zeta_odd_assistant)


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _one_minus_x2(p: int) -> str:
    # p=0 时 (1-x²)^0=1，省略（#165）。
    if p == 0:
        return ""
    return "(1-x^{2})" if p == 1 else f"(1-x^{{2}})^{{{p}}}"


def _poly_x2(a: sp.Rational, b: sp.Rational) -> tuple[str, int, int]:
    """a+bx² 的公分母/公因子与 LaTeX（复用一次多项式排版后把 x 换成 x²）。"""
    nums, denom = common_denom([a, b])
    inner, g = extract_gcd(nums)
    poly = poly_latex(inner).replace("x", "x^{2}")
    return poly, denom, g


def _render(m: int, n: int, coeffs: dict, log_latex: str, x_pow: str) -> str:
    a, b = _values(coeffs)
    poly, denom, g = _poly_x2(a, b)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    num = f"{x_pow}{_one_minus_x2(n)}{poly_part}{log_latex}"
    den = f"{denom}(1+x^{{2}})" if denom > 1 else "1+x^{2}"
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


# ---------- 奇 ζ：ζ(3) / ζ(5) ----------

def _zeta_odd(s: int, name: str, latex: str) -> TypeSpec:
    """构造 ∫ x^m(1−x²)^n(a+bx²) ln^{s−1}x/(1+x²) dx 的奇 ζ 规格。"""
    k = s - 1

    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                  s_arg: int = 1) -> sp.Expr:
        a, b = _values(coeffs)
        return (x ** m * (1 - x ** 2) ** n * (a + b * x ** 2)
                * sp.log(x) ** k / (1 + x ** 2))

    def render(m: int, n: int, coeffs: dict, q: sp.Rational, s_arg: int = 1) -> str:
        log_latex = "\\ln^{%d}x" % k if k > 1 else "\\ln x"
        return _render(m, n, coeffs, log_latex, var_pow(m))

    return TypeSpec(
        name=name,
        n_vars=2,
        constant=lambda q: sp.zeta(s),
        basis=lambda q: [],
        integrand=integrand,
        nonnegative=lambda coeffs: check_linear(*_values(coeffs)),
        render_integrand=render,
        power_role="argument",
        constant_latex=lambda q, lt=latex: lt,
        integral_assistant=make_zeta_odd_assistant(s),
    )


zeta3 = _zeta_odd(3, "zeta3", "\\zeta(3)")
zeta5 = _zeta_odd(5, "zeta5", "\\zeta(5)")
zeta7 = _zeta_odd(7, "zeta7", "\\zeta(7)")
zeta9 = _zeta_odd(9, "zeta9", "\\zeta(9)")
zeta11 = _zeta_odd(11, "zeta11", "\\zeta(11)")
zeta13 = _zeta_odd(13, "zeta13", "\\zeta(13)")
zeta15 = _zeta_odd(15, "zeta15", "\\zeta(15)")
zeta17 = _zeta_odd(17, "zeta17", "\\zeta(17)")
zeta19 = _zeta_odd(19, "zeta19", "\\zeta(19)")
zeta21 = _zeta_odd(21, "zeta21", "\\zeta(21)")
zeta23 = _zeta_odd(23, "zeta23", "\\zeta(23)")
zeta25 = _zeta_odd(25, "zeta25", "\\zeta(25)")
zeta27 = _zeta_odd(27, "zeta27", "\\zeta(27)")
zeta29 = _zeta_odd(29, "zeta29", "\\zeta(29)")
zeta31 = _zeta_odd(31, "zeta31", "\\zeta(31)")
zeta33 = _zeta_odd(33, "zeta33", "\\zeta(33)")
zeta35 = _zeta_odd(35, "zeta35", "\\zeta(35)")
zeta37 = _zeta_odd(37, "zeta37", "\\zeta(37)")
zeta39 = _zeta_odd(39, "zeta39", "\\zeta(39)")
zeta41 = _zeta_odd(41, "zeta41", "\\zeta(41)")
zeta43 = _zeta_odd(43, "zeta43", "\\zeta(43)")
zeta45 = _zeta_odd(45, "zeta45", "\\zeta(45)")
zeta47 = _zeta_odd(47, "zeta47", "\\zeta(47)")
zeta49 = _zeta_odd(49, "zeta49", "\\zeta(49)")
zeta51 = _zeta_odd(51, "zeta51", "\\zeta(51)")
zeta53 = _zeta_odd(53, "zeta53", "\\zeta(53)")
zeta55 = _zeta_odd(55, "zeta55", "\\zeta(55)")
zeta57 = _zeta_odd(57, "zeta57", "\\zeta(57)")
zeta59 = _zeta_odd(59, "zeta59", "\\zeta(59)")
zeta61 = _zeta_odd(61, "zeta61", "\\zeta(61)")
zeta63 = _zeta_odd(63, "zeta63", "\\zeta(63)")
zeta65 = _zeta_odd(65, "zeta65", "\\zeta(65)")
zeta67 = _zeta_odd(67, "zeta67", "\\zeta(67)")
zeta69 = _zeta_odd(69, "zeta69", "\\zeta(69)")
zeta71 = _zeta_odd(71, "zeta71", "\\zeta(71)")
zeta73 = _zeta_odd(73, "zeta73", "\\zeta(73)")
zeta75 = _zeta_odd(75, "zeta75", "\\zeta(75)")
zeta77 = _zeta_odd(77, "zeta77", "\\zeta(77)")
zeta79 = _zeta_odd(79, "zeta79", "\\zeta(79)")
zeta81 = _zeta_odd(81, "zeta81", "\\zeta(81)")
zeta83 = _zeta_odd(83, "zeta83", "\\zeta(83)")
zeta85 = _zeta_odd(85, "zeta85", "\\zeta(85)")
zeta87 = _zeta_odd(87, "zeta87", "\\zeta(87)")
zeta89 = _zeta_odd(89, "zeta89", "\\zeta(89)")
zeta91 = _zeta_odd(91, "zeta91", "\\zeta(91)")
zeta93 = _zeta_odd(93, "zeta93", "\\zeta(93)")
zeta95 = _zeta_odd(95, "zeta95", "\\zeta(95)")
zeta97 = _zeta_odd(97, "zeta97", "\\zeta(97)")
zeta99 = _zeta_odd(99, "zeta99", "\\zeta(99)")
zeta101 = _zeta_odd(101, "zeta101", "\\zeta(101)")
zeta103 = _zeta_odd(103, "zeta103", "\\zeta(103)")
zeta105 = _zeta_odd(105, "zeta105", "\\zeta(105)")
zeta107 = _zeta_odd(107, "zeta107", "\\zeta(107)")
zeta109 = _zeta_odd(109, "zeta109", "\\zeta(109)")
zeta111 = _zeta_odd(111, "zeta111", "\\zeta(111)")
zeta113 = _zeta_odd(113, "zeta113", "\\zeta(113)")
zeta115 = _zeta_odd(115, "zeta115", "\\zeta(115)")
zeta117 = _zeta_odd(117, "zeta117", "\\zeta(117)")
zeta119 = _zeta_odd(119, "zeta119", "\\zeta(119)")
zeta121 = _zeta_odd(121, "zeta121", "\\zeta(121)")
zeta123 = _zeta_odd(123, "zeta123", "\\zeta(123)")
zeta125 = _zeta_odd(125, "zeta125", "\\zeta(125)")
zeta127 = _zeta_odd(127, "zeta127", "\\zeta(127)")
zeta129 = _zeta_odd(129, "zeta129", "\\zeta(129)")
zeta131 = _zeta_odd(131, "zeta131", "\\zeta(131)")
zeta133 = _zeta_odd(133, "zeta133", "\\zeta(133)")
zeta135 = _zeta_odd(135, "zeta135", "\\zeta(135)")
zeta137 = _zeta_odd(137, "zeta137", "\\zeta(137)")
zeta139 = _zeta_odd(139, "zeta139", "\\zeta(139)")
zeta141 = _zeta_odd(141, "zeta141", "\\zeta(141)")
zeta143 = _zeta_odd(143, "zeta143", "\\zeta(143)")
zeta145 = _zeta_odd(145, "zeta145", "\\zeta(145)")
zeta147 = _zeta_odd(147, "zeta147", "\\zeta(147)")
zeta149 = _zeta_odd(149, "zeta149", "\\zeta(149)")
zeta151 = _zeta_odd(151, "zeta151", "\\zeta(151)")
zeta153 = _zeta_odd(153, "zeta153", "\\zeta(153)")
zeta155 = _zeta_odd(155, "zeta155", "\\zeta(155)")
zeta157 = _zeta_odd(157, "zeta157", "\\zeta(157)")
zeta159 = _zeta_odd(159, "zeta159", "\\zeta(159)")
zeta161 = _zeta_odd(161, "zeta161", "\\zeta(161)")
zeta163 = _zeta_odd(163, "zeta163", "\\zeta(163)")
zeta165 = _zeta_odd(165, "zeta165", "\\zeta(165)")
zeta167 = _zeta_odd(167, "zeta167", "\\zeta(167)")
zeta169 = _zeta_odd(169, "zeta169", "\\zeta(169)")
zeta171 = _zeta_odd(171, "zeta171", "\\zeta(171)")
zeta173 = _zeta_odd(173, "zeta173", "\\zeta(173)")
zeta175 = _zeta_odd(175, "zeta175", "\\zeta(175)")
zeta177 = _zeta_odd(177, "zeta177", "\\zeta(177)")
zeta179 = _zeta_odd(179, "zeta179", "\\zeta(179)")
zeta181 = _zeta_odd(181, "zeta181", "\\zeta(181)")
zeta183 = _zeta_odd(183, "zeta183", "\\zeta(183)")
zeta185 = _zeta_odd(185, "zeta185", "\\zeta(185)")
zeta187 = _zeta_odd(187, "zeta187", "\\zeta(187)")
zeta189 = _zeta_odd(189, "zeta189", "\\zeta(189)")
zeta191 = _zeta_odd(191, "zeta191", "\\zeta(191)")
zeta193 = _zeta_odd(193, "zeta193", "\\zeta(193)")
zeta195 = _zeta_odd(195, "zeta195", "\\zeta(195)")
zeta197 = _zeta_odd(197, "zeta197", "\\zeta(197)")
zeta199 = _zeta_odd(199, "zeta199", "\\zeta(199)")
zeta201 = _zeta_odd(201, "zeta201", "\\zeta(201)")
zeta203 = _zeta_odd(203, "zeta203", "\\zeta(203)")
zeta205 = _zeta_odd(205, "zeta205", "\\zeta(205)")
zeta207 = _zeta_odd(207, "zeta207", "\\zeta(207)")
zeta209 = _zeta_odd(209, "zeta209", "\\zeta(209)")
zeta211 = _zeta_odd(211, "zeta211", "\\zeta(211)")
zeta213 = _zeta_odd(213, "zeta213", "\\zeta(213)")
zeta215 = _zeta_odd(215, "zeta215", "\\zeta(215)")
zeta217 = _zeta_odd(217, "zeta217", "\\zeta(217)")
zeta219 = _zeta_odd(219, "zeta219", "\\zeta(219)")
zeta221 = _zeta_odd(221, "zeta221", "\\zeta(221)")
zeta223 = _zeta_odd(223, "zeta223", "\\zeta(223)")
zeta225 = _zeta_odd(225, "zeta225", "\\zeta(225)")
zeta227 = _zeta_odd(227, "zeta227", "\\zeta(227)")
zeta229 = _zeta_odd(229, "zeta229", "\\zeta(229)")
zeta231 = _zeta_odd(231, "zeta231", "\\zeta(231)")
zeta233 = _zeta_odd(233, "zeta233", "\\zeta(233)")
zeta235 = _zeta_odd(235, "zeta235", "\\zeta(235)")
zeta237 = _zeta_odd(237, "zeta237", "\\zeta(237)")
zeta239 = _zeta_odd(239, "zeta239", "\\zeta(239)")
zeta241 = _zeta_odd(241, "zeta241", "\\zeta(241)")
zeta243 = _zeta_odd(243, "zeta243", "\\zeta(243)")
zeta245 = _zeta_odd(245, "zeta245", "\\zeta(245)")
zeta247 = _zeta_odd(247, "zeta247", "\\zeta(247)")
zeta249 = _zeta_odd(249, "zeta249", "\\zeta(249)")
zeta251 = _zeta_odd(251, "zeta251", "\\zeta(251)")
zeta253 = _zeta_odd(253, "zeta253", "\\zeta(253)")
zeta255 = _zeta_odd(255, "zeta255", "\\zeta(255)")
zeta257 = _zeta_odd(257, "zeta257", "\\zeta(257)")
zeta259 = _zeta_odd(259, "zeta259", "\\zeta(259)")
zeta261 = _zeta_odd(261, "zeta261", "\\zeta(261)")
zeta263 = _zeta_odd(263, "zeta263", "\\zeta(263)")
zeta265 = _zeta_odd(265, "zeta265", "\\zeta(265)")
zeta267 = _zeta_odd(267, "zeta267", "\\zeta(267)")
zeta269 = _zeta_odd(269, "zeta269", "\\zeta(269)")
zeta271 = _zeta_odd(271, "zeta271", "\\zeta(271)")
zeta273 = _zeta_odd(273, "zeta273", "\\zeta(273)")
zeta275 = _zeta_odd(275, "zeta275", "\\zeta(275)")
zeta277 = _zeta_odd(277, "zeta277", "\\zeta(277)")
zeta279 = _zeta_odd(279, "zeta279", "\\zeta(279)")
zeta281 = _zeta_odd(281, "zeta281", "\\zeta(281)")
zeta283 = _zeta_odd(283, "zeta283", "\\zeta(283)")
zeta285 = _zeta_odd(285, "zeta285", "\\zeta(285)")
zeta287 = _zeta_odd(287, "zeta287", "\\zeta(287)")
zeta289 = _zeta_odd(289, "zeta289", "\\zeta(289)")
zeta291 = _zeta_odd(291, "zeta291", "\\zeta(291)")
zeta293 = _zeta_odd(293, "zeta293", "\\zeta(293)")
zeta295 = _zeta_odd(295, "zeta295", "\\zeta(295)")
zeta297 = _zeta_odd(297, "zeta297", "\\zeta(297)")
zeta299 = _zeta_odd(299, "zeta299", "\\zeta(299)")
zeta301 = _zeta_odd(301, "zeta301", "\\zeta(301)")
zeta303 = _zeta_odd(303, "zeta303", "\\zeta(303)")
zeta305 = _zeta_odd(305, "zeta305", "\\zeta(305)")
zeta307 = _zeta_odd(307, "zeta307", "\\zeta(307)")
zeta309 = _zeta_odd(309, "zeta309", "\\zeta(309)")
zeta311 = _zeta_odd(311, "zeta311", "\\zeta(311)")
zeta313 = _zeta_odd(313, "zeta313", "\\zeta(313)")
zeta315 = _zeta_odd(315, "zeta315", "\\zeta(315)")
zeta317 = _zeta_odd(317, "zeta317", "\\zeta(317)")
zeta319 = _zeta_odd(319, "zeta319", "\\zeta(319)")
zeta321 = _zeta_odd(321, "zeta321", "\\zeta(321)")
zeta323 = _zeta_odd(323, "zeta323", "\\zeta(323)")
zeta325 = _zeta_odd(325, "zeta325", "\\zeta(325)")
zeta327 = _zeta_odd(327, "zeta327", "\\zeta(327)")
zeta329 = _zeta_odd(329, "zeta329", "\\zeta(329)")
zeta331 = _zeta_odd(331, "zeta331", "\\zeta(331)")
zeta333 = _zeta_odd(333, "zeta333", "\\zeta(333)")
zeta335 = _zeta_odd(335, "zeta335", "\\zeta(335)")
zeta337 = _zeta_odd(337, "zeta337", "\\zeta(337)")
zeta339 = _zeta_odd(339, "zeta339", "\\zeta(339)")
zeta341 = _zeta_odd(341, "zeta341", "\\zeta(341)")
zeta343 = _zeta_odd(343, "zeta343", "\\zeta(343)")
zeta345 = _zeta_odd(345, "zeta345", "\\zeta(345)")
zeta347 = _zeta_odd(347, "zeta347", "\\zeta(347)")
zeta349 = _zeta_odd(349, "zeta349", "\\zeta(349)")
zeta351 = _zeta_odd(351, "zeta351", "\\zeta(351)")
zeta353 = _zeta_odd(353, "zeta353", "\\zeta(353)")
zeta355 = _zeta_odd(355, "zeta355", "\\zeta(355)")
zeta357 = _zeta_odd(357, "zeta357", "\\zeta(357)")
zeta359 = _zeta_odd(359, "zeta359", "\\zeta(359)")
zeta361 = _zeta_odd(361, "zeta361", "\\zeta(361)")
zeta363 = _zeta_odd(363, "zeta363", "\\zeta(363)")
zeta365 = _zeta_odd(365, "zeta365", "\\zeta(365)")
zeta367 = _zeta_odd(367, "zeta367", "\\zeta(367)")
zeta369 = _zeta_odd(369, "zeta369", "\\zeta(369)")
zeta371 = _zeta_odd(371, "zeta371", "\\zeta(371)")
zeta373 = _zeta_odd(373, "zeta373", "\\zeta(373)")
zeta375 = _zeta_odd(375, "zeta375", "\\zeta(375)")
zeta377 = _zeta_odd(377, "zeta377", "\\zeta(377)")
zeta379 = _zeta_odd(379, "zeta379", "\\zeta(379)")
zeta381 = _zeta_odd(381, "zeta381", "\\zeta(381)")
zeta383 = _zeta_odd(383, "zeta383", "\\zeta(383)")
zeta385 = _zeta_odd(385, "zeta385", "\\zeta(385)")
zeta387 = _zeta_odd(387, "zeta387", "\\zeta(387)")
zeta389 = _zeta_odd(389, "zeta389", "\\zeta(389)")
zeta391 = _zeta_odd(391, "zeta391", "\\zeta(391)")
zeta393 = _zeta_odd(393, "zeta393", "\\zeta(393)")
zeta395 = _zeta_odd(395, "zeta395", "\\zeta(395)")
zeta397 = _zeta_odd(397, "zeta397", "\\zeta(397)")
zeta399 = _zeta_odd(399, "zeta399", "\\zeta(399)")
zeta401 = _zeta_odd(401, "zeta401", "\\zeta(401)")
zeta403 = _zeta_odd(403, "zeta403", "\\zeta(403)")
zeta405 = _zeta_odd(405, "zeta405", "\\zeta(405)")
zeta407 = _zeta_odd(407, "zeta407", "\\zeta(407)")
zeta409 = _zeta_odd(409, "zeta409", "\\zeta(409)")
zeta411 = _zeta_odd(411, "zeta411", "\\zeta(411)")
zeta413 = _zeta_odd(413, "zeta413", "\\zeta(413)")
zeta415 = _zeta_odd(415, "zeta415", "\\zeta(415)")
zeta417 = _zeta_odd(417, "zeta417", "\\zeta(417)")
zeta419 = _zeta_odd(419, "zeta419", "\\zeta(419)")
zeta421 = _zeta_odd(421, "zeta421", "\\zeta(421)")
zeta423 = _zeta_odd(423, "zeta423", "\\zeta(423)")
zeta425 = _zeta_odd(425, "zeta425", "\\zeta(425)")
zeta427 = _zeta_odd(427, "zeta427", "\\zeta(427)")
zeta429 = _zeta_odd(429, "zeta429", "\\zeta(429)")
zeta431 = _zeta_odd(431, "zeta431", "\\zeta(431)")
zeta433 = _zeta_odd(433, "zeta433", "\\zeta(433)")
zeta435 = _zeta_odd(435, "zeta435", "\\zeta(435)")
zeta437 = _zeta_odd(437, "zeta437", "\\zeta(437)")
zeta439 = _zeta_odd(439, "zeta439", "\\zeta(439)")
zeta441 = _zeta_odd(441, "zeta441", "\\zeta(441)")
zeta443 = _zeta_odd(443, "zeta443", "\\zeta(443)")
zeta445 = _zeta_odd(445, "zeta445", "\\zeta(445)")
zeta447 = _zeta_odd(447, "zeta447", "\\zeta(447)")
zeta449 = _zeta_odd(449, "zeta449", "\\zeta(449)")
zeta451 = _zeta_odd(451, "zeta451", "\\zeta(451)")
zeta453 = _zeta_odd(453, "zeta453", "\\zeta(453)")
zeta455 = _zeta_odd(455, "zeta455", "\\zeta(455)")
zeta457 = _zeta_odd(457, "zeta457", "\\zeta(457)")
zeta459 = _zeta_odd(459, "zeta459", "\\zeta(459)")
zeta461 = _zeta_odd(461, "zeta461", "\\zeta(461)")
zeta463 = _zeta_odd(463, "zeta463", "\\zeta(463)")
zeta465 = _zeta_odd(465, "zeta465", "\\zeta(465)")
zeta467 = _zeta_odd(467, "zeta467", "\\zeta(467)")
zeta469 = _zeta_odd(469, "zeta469", "\\zeta(469)")
zeta471 = _zeta_odd(471, "zeta471", "\\zeta(471)")
zeta473 = _zeta_odd(473, "zeta473", "\\zeta(473)")
zeta475 = _zeta_odd(475, "zeta475", "\\zeta(475)")
zeta477 = _zeta_odd(477, "zeta477", "\\zeta(477)")
zeta479 = _zeta_odd(479, "zeta479", "\\zeta(479)")
zeta481 = _zeta_odd(481, "zeta481", "\\zeta(481)")
zeta483 = _zeta_odd(483, "zeta483", "\\zeta(483)")
zeta485 = _zeta_odd(485, "zeta485", "\\zeta(485)")
zeta487 = _zeta_odd(487, "zeta487", "\\zeta(487)")
zeta489 = _zeta_odd(489, "zeta489", "\\zeta(489)")
zeta491 = _zeta_odd(491, "zeta491", "\\zeta(491)")
zeta493 = _zeta_odd(493, "zeta493", "\\zeta(493)")
zeta495 = _zeta_odd(495, "zeta495", "\\zeta(495)")
zeta497 = _zeta_odd(497, "zeta497", "\\zeta(497)")
zeta499 = _zeta_odd(499, "zeta499", "\\zeta(499)")
zeta501 = _zeta_odd(501, "zeta501", "\\zeta(501)")
zeta503 = _zeta_odd(503, "zeta503", "\\zeta(503)")
zeta505 = _zeta_odd(505, "zeta505", "\\zeta(505)")
zeta507 = _zeta_odd(507, "zeta507", "\\zeta(507)")
zeta509 = _zeta_odd(509, "zeta509", "\\zeta(509)")
zeta511 = _zeta_odd(511, "zeta511", "\\zeta(511)")
zeta513 = _zeta_odd(513, "zeta513", "\\zeta(513)")
zeta515 = _zeta_odd(515, "zeta515", "\\zeta(515)")
zeta517 = _zeta_odd(517, "zeta517", "\\zeta(517)")
zeta519 = _zeta_odd(519, "zeta519", "\\zeta(519)")
zeta521 = _zeta_odd(521, "zeta521", "\\zeta(521)")
zeta523 = _zeta_odd(523, "zeta523", "\\zeta(523)")
zeta525 = _zeta_odd(525, "zeta525", "\\zeta(525)")
zeta527 = _zeta_odd(527, "zeta527", "\\zeta(527)")
zeta529 = _zeta_odd(529, "zeta529", "\\zeta(529)")
zeta531 = _zeta_odd(531, "zeta531", "\\zeta(531)")
zeta533 = _zeta_odd(533, "zeta533", "\\zeta(533)")
zeta535 = _zeta_odd(535, "zeta535", "\\zeta(535)")
zeta537 = _zeta_odd(537, "zeta537", "\\zeta(537)")
zeta539 = _zeta_odd(539, "zeta539", "\\zeta(539)")
zeta541 = _zeta_odd(541, "zeta541", "\\zeta(541)")
zeta543 = _zeta_odd(543, "zeta543", "\\zeta(543)")
zeta545 = _zeta_odd(545, "zeta545", "\\zeta(545)")
zeta547 = _zeta_odd(547, "zeta547", "\\zeta(547)")
zeta549 = _zeta_odd(549, "zeta549", "\\zeta(549)")
zeta551 = _zeta_odd(551, "zeta551", "\\zeta(551)")
zeta553 = _zeta_odd(553, "zeta553", "\\zeta(553)")
zeta555 = _zeta_odd(555, "zeta555", "\\zeta(555)")
zeta557 = _zeta_odd(557, "zeta557", "\\zeta(557)")
zeta559 = _zeta_odd(559, "zeta559", "\\zeta(559)")
zeta561 = _zeta_odd(561, "zeta561", "\\zeta(561)")
zeta563 = _zeta_odd(563, "zeta563", "\\zeta(563)")
zeta565 = _zeta_odd(565, "zeta565", "\\zeta(565)")
zeta567 = _zeta_odd(567, "zeta567", "\\zeta(567)")
zeta569 = _zeta_odd(569, "zeta569", "\\zeta(569)")
zeta571 = _zeta_odd(571, "zeta571", "\\zeta(571)")
zeta573 = _zeta_odd(573, "zeta573", "\\zeta(573)")
zeta575 = _zeta_odd(575, "zeta575", "\\zeta(575)")
zeta577 = _zeta_odd(577, "zeta577", "\\zeta(577)")
zeta579 = _zeta_odd(579, "zeta579", "\\zeta(579)")
zeta581 = _zeta_odd(581, "zeta581", "\\zeta(581)")
zeta583 = _zeta_odd(583, "zeta583", "\\zeta(583)")
zeta585 = _zeta_odd(585, "zeta585", "\\zeta(585)")
zeta587 = _zeta_odd(587, "zeta587", "\\zeta(587)")
zeta589 = _zeta_odd(589, "zeta589", "\\zeta(589)")
zeta591 = _zeta_odd(591, "zeta591", "\\zeta(591)")
zeta593 = _zeta_odd(593, "zeta593", "\\zeta(593)")
zeta595 = _zeta_odd(595, "zeta595", "\\zeta(595)")
zeta597 = _zeta_odd(597, "zeta597", "\\zeta(597)")
zeta599 = _zeta_odd(599, "zeta599", "\\zeta(599)")
zeta601 = _zeta_odd(601, "zeta601", "\\zeta(601)")
zeta603 = _zeta_odd(603, "zeta603", "\\zeta(603)")
zeta605 = _zeta_odd(605, "zeta605", "\\zeta(605)")
zeta607 = _zeta_odd(607, "zeta607", "\\zeta(607)")
zeta609 = _zeta_odd(609, "zeta609", "\\zeta(609)")
zeta611 = _zeta_odd(611, "zeta611", "\\zeta(611)")
zeta613 = _zeta_odd(613, "zeta613", "\\zeta(613)")
zeta615 = _zeta_odd(615, "zeta615", "\\zeta(615)")
zeta617 = _zeta_odd(617, "zeta617", "\\zeta(617)")
zeta619 = _zeta_odd(619, "zeta619", "\\zeta(619)")
zeta621 = _zeta_odd(621, "zeta621", "\\zeta(621)")
zeta623 = _zeta_odd(623, "zeta623", "\\zeta(623)")
zeta625 = _zeta_odd(625, "zeta625", "\\zeta(625)")
zeta627 = _zeta_odd(627, "zeta627", "\\zeta(627)")
zeta629 = _zeta_odd(629, "zeta629", "\\zeta(629)")
zeta631 = _zeta_odd(631, "zeta631", "\\zeta(631)")
zeta633 = _zeta_odd(633, "zeta633", "\\zeta(633)")
zeta635 = _zeta_odd(635, "zeta635", "\\zeta(635)")
zeta637 = _zeta_odd(637, "zeta637", "\\zeta(637)")
zeta639 = _zeta_odd(639, "zeta639", "\\zeta(639)")
zeta641 = _zeta_odd(641, "zeta641", "\\zeta(641)")
zeta643 = _zeta_odd(643, "zeta643", "\\zeta(643)")
zeta645 = _zeta_odd(645, "zeta645", "\\zeta(645)")
zeta647 = _zeta_odd(647, "zeta647", "\\zeta(647)")
zeta649 = _zeta_odd(649, "zeta649", "\\zeta(649)")
zeta651 = _zeta_odd(651, "zeta651", "\\zeta(651)")
zeta653 = _zeta_odd(653, "zeta653", "\\zeta(653)")
zeta655 = _zeta_odd(655, "zeta655", "\\zeta(655)")
zeta657 = _zeta_odd(657, "zeta657", "\\zeta(657)")
zeta659 = _zeta_odd(659, "zeta659", "\\zeta(659)")
zeta661 = _zeta_odd(661, "zeta661", "\\zeta(661)")
zeta663 = _zeta_odd(663, "zeta663", "\\zeta(663)")
zeta665 = _zeta_odd(665, "zeta665", "\\zeta(665)")
zeta667 = _zeta_odd(667, "zeta667", "\\zeta(667)")
zeta669 = _zeta_odd(669, "zeta669", "\\zeta(669)")
zeta671 = _zeta_odd(671, "zeta671", "\\zeta(671)")
zeta673 = _zeta_odd(673, "zeta673", "\\zeta(673)")
zeta675 = _zeta_odd(675, "zeta675", "\\zeta(675)")
zeta677 = _zeta_odd(677, "zeta677", "\\zeta(677)")
zeta679 = _zeta_odd(679, "zeta679", "\\zeta(679)")
zeta681 = _zeta_odd(681, "zeta681", "\\zeta(681)")
zeta683 = _zeta_odd(683, "zeta683", "\\zeta(683)")
zeta685 = _zeta_odd(685, "zeta685", "\\zeta(685)")
zeta687 = _zeta_odd(687, "zeta687", "\\zeta(687)")
zeta689 = _zeta_odd(689, "zeta689", "\\zeta(689)")
zeta691 = _zeta_odd(691, "zeta691", "\\zeta(691)")
zeta693 = _zeta_odd(693, "zeta693", "\\zeta(693)")
zeta695 = _zeta_odd(695, "zeta695", "\\zeta(695)")
zeta697 = _zeta_odd(697, "zeta697", "\\zeta(697)")
zeta699 = _zeta_odd(699, "zeta699", "\\zeta(699)")
zeta701 = _zeta_odd(701, "zeta701", "\\zeta(701)")
zeta703 = _zeta_odd(703, "zeta703", "\\zeta(703)")
zeta705 = _zeta_odd(705, "zeta705", "\\zeta(705)")
zeta707 = _zeta_odd(707, "zeta707", "\\zeta(707)")
zeta709 = _zeta_odd(709, "zeta709", "\\zeta(709)")
zeta711 = _zeta_odd(711, "zeta711", "\\zeta(711)")
zeta713 = _zeta_odd(713, "zeta713", "\\zeta(713)")
zeta715 = _zeta_odd(715, "zeta715", "\\zeta(715)")
zeta717 = _zeta_odd(717, "zeta717", "\\zeta(717)")
zeta719 = _zeta_odd(719, "zeta719", "\\zeta(719)")
zeta721 = _zeta_odd(721, "zeta721", "\\zeta(721)")
zeta723 = _zeta_odd(723, "zeta723", "\\zeta(723)")
zeta725 = _zeta_odd(725, "zeta725", "\\zeta(725)")
zeta727 = _zeta_odd(727, "zeta727", "\\zeta(727)")
zeta729 = _zeta_odd(729, "zeta729", "\\zeta(729)")
zeta731 = _zeta_odd(731, "zeta731", "\\zeta(731)")
zeta733 = _zeta_odd(733, "zeta733", "\\zeta(733)")
zeta735 = _zeta_odd(735, "zeta735", "\\zeta(735)")
zeta737 = _zeta_odd(737, "zeta737", "\\zeta(737)")
zeta739 = _zeta_odd(739, "zeta739", "\\zeta(739)")
zeta741 = _zeta_odd(741, "zeta741", "\\zeta(741)")
zeta743 = _zeta_odd(743, "zeta743", "\\zeta(743)")
zeta745 = _zeta_odd(745, "zeta745", "\\zeta(745)")
zeta747 = _zeta_odd(747, "zeta747", "\\zeta(747)")
zeta749 = _zeta_odd(749, "zeta749", "\\zeta(749)")
zeta751 = _zeta_odd(751, "zeta751", "\\zeta(751)")
zeta753 = _zeta_odd(753, "zeta753", "\\zeta(753)")
zeta755 = _zeta_odd(755, "zeta755", "\\zeta(755)")
zeta757 = _zeta_odd(757, "zeta757", "\\zeta(757)")
zeta759 = _zeta_odd(759, "zeta759", "\\zeta(759)")
zeta761 = _zeta_odd(761, "zeta761", "\\zeta(761)")
zeta763 = _zeta_odd(763, "zeta763", "\\zeta(763)")
zeta765 = _zeta_odd(765, "zeta765", "\\zeta(765)")
zeta767 = _zeta_odd(767, "zeta767", "\\zeta(767)")
zeta769 = _zeta_odd(769, "zeta769", "\\zeta(769)")
zeta771 = _zeta_odd(771, "zeta771", "\\zeta(771)")
zeta773 = _zeta_odd(773, "zeta773", "\\zeta(773)")
zeta775 = _zeta_odd(775, "zeta775", "\\zeta(775)")
zeta777 = _zeta_odd(777, "zeta777", "\\zeta(777)")
zeta779 = _zeta_odd(779, "zeta779", "\\zeta(779)")
zeta781 = _zeta_odd(781, "zeta781", "\\zeta(781)")
zeta783 = _zeta_odd(783, "zeta783", "\\zeta(783)")
zeta785 = _zeta_odd(785, "zeta785", "\\zeta(785)")
zeta787 = _zeta_odd(787, "zeta787", "\\zeta(787)")
zeta789 = _zeta_odd(789, "zeta789", "\\zeta(789)")
zeta791 = _zeta_odd(791, "zeta791", "\\zeta(791)")
zeta793 = _zeta_odd(793, "zeta793", "\\zeta(793)")
zeta795 = _zeta_odd(795, "zeta795", "\\zeta(795)")
zeta797 = _zeta_odd(797, "zeta797", "\\zeta(797)")
zeta799 = _zeta_odd(799, "zeta799", "\\zeta(799)")
zeta801 = _zeta_odd(801, "zeta801", "\\zeta(801)")
zeta803 = _zeta_odd(803, "zeta803", "\\zeta(803)")
zeta805 = _zeta_odd(805, "zeta805", "\\zeta(805)")
zeta807 = _zeta_odd(807, "zeta807", "\\zeta(807)")
zeta809 = _zeta_odd(809, "zeta809", "\\zeta(809)")
zeta811 = _zeta_odd(811, "zeta811", "\\zeta(811)")
zeta813 = _zeta_odd(813, "zeta813", "\\zeta(813)")
zeta815 = _zeta_odd(815, "zeta815", "\\zeta(815)")
zeta817 = _zeta_odd(817, "zeta817", "\\zeta(817)")
zeta819 = _zeta_odd(819, "zeta819", "\\zeta(819)")
zeta821 = _zeta_odd(821, "zeta821", "\\zeta(821)")
zeta823 = _zeta_odd(823, "zeta823", "\\zeta(823)")
zeta825 = _zeta_odd(825, "zeta825", "\\zeta(825)")
zeta827 = _zeta_odd(827, "zeta827", "\\zeta(827)")
zeta829 = _zeta_odd(829, "zeta829", "\\zeta(829)")
zeta831 = _zeta_odd(831, "zeta831", "\\zeta(831)")
zeta833 = _zeta_odd(833, "zeta833", "\\zeta(833)")
zeta835 = _zeta_odd(835, "zeta835", "\\zeta(835)")
zeta837 = _zeta_odd(837, "zeta837", "\\zeta(837)")
zeta839 = _zeta_odd(839, "zeta839", "\\zeta(839)")
zeta841 = _zeta_odd(841, "zeta841", "\\zeta(841)")
zeta843 = _zeta_odd(843, "zeta843", "\\zeta(843)")
zeta845 = _zeta_odd(845, "zeta845", "\\zeta(845)")
zeta847 = _zeta_odd(847, "zeta847", "\\zeta(847)")
zeta849 = _zeta_odd(849, "zeta849", "\\zeta(849)")
zeta851 = _zeta_odd(851, "zeta851", "\\zeta(851)")
zeta853 = _zeta_odd(853, "zeta853", "\\zeta(853)")
zeta855 = _zeta_odd(855, "zeta855", "\\zeta(855)")
zeta857 = _zeta_odd(857, "zeta857", "\\zeta(857)")
zeta859 = _zeta_odd(859, "zeta859", "\\zeta(859)")
zeta861 = _zeta_odd(861, "zeta861", "\\zeta(861)")
zeta863 = _zeta_odd(863, "zeta863", "\\zeta(863)")


# ---------- Catalan 常数 ----------

def _catalan_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                       s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return (x ** (2 * m) * (1 - x ** 2) ** n * (a + b * x ** 2)
            * sp.log(1 / x) / (1 + x ** 2))


def _catalan_render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    return _render(m, n, coeffs, "\\ln(1/x)", f"x^{{{2 * m}}}")


catalan = TypeSpec(
    name="catalan",
    n_vars=2,
    constant=lambda q: sp.Catalan,
    basis=lambda q: [],
    integrand=_catalan_integrand,
    nonnegative=lambda coeffs: check_linear(*_values(coeffs)),
    render_integrand=_catalan_render,
    power_role="argument",
    constant_latex=lambda q: "C",
    integral_assistant=make_log_assistant("catalan"),
)


# ---------- π 的幂 pi_n ----------

def _pi_n_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                    s: int = 1) -> sp.Expr:
    N = int(q)
    a, b = _values(coeffs)
    return (x ** m * (1 - x ** 2) ** n * (a + b * x ** 2)
            * sp.log(1 / x) ** (N - 1) / (1 + x ** 2))


def _pi_n_render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    N = int(q)
    log_latex = ("\\ln^{%d}(1/x)" % (N - 1)) if N - 1 > 1 else "\\ln(1/x)"
    return _render(m, n, coeffs, log_latex, var_pow(m))


pi_n = TypeSpec(
    name="pi_n",
    n_vars=2,
    constant=lambda q: sp.pi ** int(q),
    basis=lambda q: [],
    integrand=_pi_n_integrand,
    nonnegative=lambda coeffs: check_linear(*_values(coeffs)),
    render_integrand=_pi_n_render,
    power_role="argument",
    constant_latex=lambda q: f"\\pi^{{{int(q)}}}",
    integral_assistant=make_log_assistant("pi_n"),
)
