%% Numeric physics bibliography in citation order, with DOI-linked titles.
ENTRY { author title journal volume pages year doi url school publisher note } {} {}
INTEGERS { nameptr numnames maxnames }
STRINGS { namelist }
FUNCTION {not} { { #0 } { #1 } if$ }
FUNCTION {and} { 'skip$ { pop$ #0 } if$ }
FUNCTION {authors}
{ author empty$
  { skip$ }
  { author 'namelist :=
    namelist num.names$ 'numnames :=
    numnames #5 > { #3 } { numnames } if$ 'maxnames :=
    #1 'nameptr :=
    { nameptr maxnames > not }
    { nameptr #1 >
        { nameptr numnames = numnames maxnames = and
           { numnames #2 = { " and " } { ", and " } if$ }
           { ", " }
          if$ write$ }
        { skip$ }
      if$
      namelist nameptr "{f.~}{vv~}{ll}{, jj}" format.name$ write$
      nameptr #1 + 'nameptr :=
    }
    while$
    maxnames numnames < { " \emph{et~al.}" write$ } { skip$ } if$
  }
  if$
}
FUNCTION {item.open}
{ newline$ "\bibitem{" write$ cite$ write$ "}" write$ newline$
  authors ", " write$
  doi empty$
    { url empty$ { title write$ } { "\href{" write$ url write$ "}{" write$ title write$ "}" write$ } if$ }
    { "\href{https://doi.org/" write$ doi write$ "}{" write$ title write$ "}" write$ }
  if$
}
FUNCTION {item.close} { " (" write$ year write$ ")." write$ newline$ }
FUNCTION {article}
{ item.open ", \emph{" write$ journal write$ "}" write$
  volume empty$ { skip$ } { " \textbf{" write$ volume write$ "}" write$ } if$
  pages empty$ { skip$ } { ", " write$ pages write$ } if$
  note empty$ { skip$ } { ", " write$ note write$ } if$
  item.close
}
FUNCTION {phdthesis}
{ item.open ", Ph.D. thesis, " write$ school write$ item.close }
FUNCTION {misc}
{ item.open publisher empty$ { skip$ } { ", " write$ publisher write$ } if$ item.close }
FUNCTION {default.type} { misc }
FUNCTION {begin.bib} { "\begin{thebibliography}{99}" write$ newline$ }
FUNCTION {end.bib} { newline$ "\end{thebibliography}" write$ newline$ }
READ
EXECUTE {begin.bib}
ITERATE {call.type$}
EXECUTE {end.bib}
