% Octave only, for char(string(text)) in exp5's CSV exporter.
function out = string(text)
  assert(ischar(text) && rows(text) <= 1, 'Expected one CSV text field');
  out = text;
end
