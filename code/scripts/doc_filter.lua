-- doc_filter.lua: a filter for pandoc, used by code/scripts/build_doc.py when it turns a Markdown document of
-- PROJECT qg (Toward Quantum Gravity) into LaTeX.
--
-- What it does: every block of program output or source code of the Markdown text (a "fenced code block") becomes
-- a LaTeX environment "Verbatim" of the package fvextra, in a small font, in which a line that is too long for the
-- page is broken instead of running into the margin; a block of the class "listing" (```{.text .listing}) is set
-- in a still smaller font. A symbol-definitions div prints registry rows as a definition list in the article.
function CodeBlock(el)
  if FORMAT:match('latex') then
    local text = el.text
    -- the text is printed as it is; the only sequence that cannot occur inside the environment is its own end
    if text:find('\\end{Verbatim}', 1, true) then
      error('a code block contains the text \\end{Verbatim}')
    end

    -- a listing (a block of the class "listing": the long tables of symbols of the files read) is set smaller
    local size = '\\footnotesize'
    for _, c in ipairs(el.classes) do
      if c == 'listing' then size = '\\scriptsize' end
    end
    local opts = 'fontsize=' .. size .. ',breaklines=true,breakanywhere=true,breaksymbolleft={},samepage=false'
    return pandoc.RawBlock('latex', '\\begin{Verbatim}[' .. opts .. ']\n' .. text .. '\n\\end{Verbatim}')
  end
  return nil
end

function Div(el)
  if not FORMAT:match('latex') or not el.classes:includes('symbol-definitions') then
    return nil
  end
  local entries = pandoc.List()
  for _, block in ipairs(el.content) do
    if block.t == 'Table' then
      for _, body in ipairs(block.bodies) do
        for _, row in ipairs(body.body) do
          local name, meaning, definition = table.unpack(row.cells)
          local explanation = meaning.contents:clone()
          explanation:extend(definition.contents)
          entries:insert({ name.contents[1].content, { explanation } })
        end
      end
    end
  end
  if #entries == 0 then
    error('a symbol-definitions block has no registry rows')
  end
  return pandoc.DefinitionList(entries)
end
