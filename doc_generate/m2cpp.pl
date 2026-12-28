#!/usr/bin/perl

if ($#ARGV != 0)
{
  die "Argument must contain filename $#ARGV"
}
else
{
  $fname=$ARGV[0];
}

# If we have a .m file inside a (@)-folder with the same name :
# we will read each file of this folder
if ($fname =~ /^(.*)\@([\d\w-_]*)[\/\\](\2)\.m/)
{
  $name = $2;
  $nameExt = $name.".m";
  $dir = $1."@".$name."/\*.m";
  @fic = glob($dir);
  $i = 0;
  @listeFic[0] = $fname;
  foreach $my_test (@fic)
  {
    if (!($my_test =~ $nameExt))
    {
      $i++;
      @listeFic[$i] = $my_test;
    }
  }
}
# otherwise @-folder, but .m with a different name : ignore it
elsif ($fname =~ /^(.*)\@([\d\w-_]*)[\/\\](.*)\.m/)
{
}
# otherwise
else
{
  @listeFic[0] = $fname;
}
# ---------------------------------------------------------------------------
# matlab_help_to_doxygen: rewrite MATLAB-style help as %> comments.
#  - the first comment block of a file (class/function H1 help) is moved
#    right before the classdef line;
#  - the help block that follows a "function" line is moved before it;
#  - plain % comment lines just before a property inside a properties
#    block become %> lines.
# Existing %> comments are left untouched. The leading "NAME" token of an
# H1 line is dropped so that the brief reads as a sentence.
# ---------------------------------------------------------------------------
sub strip_h1 {
  my ($line, $name) = @_;
  if (defined $name && $line =~ /^(\s*)%\s*([A-Za-z0-9_.]+)\s+(.*)$/s) {
    my ($ind, $tok, $rest) = ($1, $2, $3);
    $tok =~ s/.*\.//;
    return "$ind% $rest" if uc($tok) eq uc($name);
  }
  return $line;
}

sub to_doxy {
  my ($line, $indent) = @_;
  my $l = $line;
  $l =~ s/^\s*%(?!>)/$indent%>/;
  return $l;
}

sub matlab_help_to_doxygen {
  my @L = @_;
  my @out;
  my $n = scalar(@L);
  my $i = 0;

  # 1) leading comment block of the file -> before classdef
  my @head;
  while ($i < $n && $L[$i] =~ /^\s*$/) { push @out, $L[$i]; $i++; }
  if ($i < $n && $L[$i] =~ /^\s*%(?!>)/) {
    while ($i < $n && $L[$i] =~ /^\s*%/) { push @head, $L[$i]; $i++; }
  }
  my $has_classdef = grep { /^\s*classdef\b/ } @L;
  my $head_pending = (@head && $has_classdef) ? 1 : 0;
  push @out, @head if (@head && !$has_classdef);

  my $in_props = 0;
  my @pending;   # comment lines waiting to know what follows them
  for (; $i < $n; $i++) {
    my $line = $L[$i];

    if ($line =~ /^\s*classdef\b/ && $head_pending) {
      my ($cls) = $line =~ /classdef\s*(?:\([^)]*\))?\s*(\w+)/;
      my ($ind) = $line =~ /^(\s*)/;
      $head[0] = strip_h1($head[0], $cls);
      push @out, map { to_doxy($_, $ind) } @head;
      $head_pending = 0;
    }

    if ($line =~ /^\s*properties\b/) { $in_props = 1; push @out, $line; next; }
    if ($in_props) {
      if ($line =~ /^\s*%(?!>)/) { push @pending, $line; next; }
      if ($line =~ /^\s*end\b/) { push @out, @pending; @pending = (); $in_props = 0; push @out, $line; next; }
      if ($line =~ /^\s*$/) { push @out, @pending; @pending = (); push @out, $line; next; }
      my ($ind) = $line =~ /^(\s*)/;
      push @out, map { to_doxy($_, $ind) } @pending; @pending = ();
      push @out, $line;
      next;
    }

    if ($line =~ /^(\s*)function\b/) {
      my $ind = $1;
      my ($fname) = $line =~ /function\s*(?:\[[^\]]*\]\s*=|\w+\s*=)?\s*([\w.]+)/;
      # collect continuation lines of the signature
      my @sig = ($line);
      while ($sig[-1] =~ /\.\.\.\s*$/ && $i + 1 < $n) { $i++; push @sig, $L[$i]; }
      my @help;
      while ($i + 1 < $n && $L[$i+1] =~ /^\s*%(?!>)/) { $i++; push @help, $L[$i]; }
      if (@help) {
        $help[0] = strip_h1($help[0], $fname);
        push @out, map { to_doxy($_, $ind) } @help;
      }
      push @out, @sig;
      next;
    }

    push @out, $line;
  }
  push @out, @pending;
  return join('', @out);
}

$output = "";
foreach $my_fic (@listeFic)
{

  # Convert the standard MATLAB help into Doxygen (%>) comments, then parse
  # the converted text exactly as before.
  open(my $raw, '<', $my_fic);
  my @src = <$raw>;
  close($raw);
  my $converted = matlab_help_to_doxygen(@src);
  open(my $in, '<', \$converted);

  $declTypeDef="";
  $inClass = 0;
  $inAbstractMethodBlock = 0;
  $listeProperties = 0;
  $listeEnumeration = 0;

  $methodAttribute = "";


  while (<$in>)
  {
    if (/(^\s*)(%>)(.*)/)
    {
      $output=$output."$1///$3";
    }
    if (($listeProperties == 1) && (/(^\s*\bend\b\s*)/))
    {
      $listeProperties = 0;
    }
    if (($inAbstractMethodBlock == 1) && (/(^\s*\bend\b\s*)/))
    {
      $inAbstractMethodBlock = 0;
    }
    if (($listeProperties == 1) && (/^\s*([\w\d]*)\s*(=\s*[\w\d{}'',\s\[\]\.]*)?.*(%>.*)?/))
    {
      $propertyName = $1;
      $propertyValue = $2;
      $propertyComment = $3;
      if (!($propertyName =~ /^$/))
      {
        if ($typeProperties =~ /Constant/)
        {
          $properties = $propertyName."$propertyValue;$propertyComment";
        }
        else
        {
          $properties = $propertyName.";$propertyComment";
        }

        $properties =~ s/%>/\/\/\//g;
        $properties =~ s/%/\/\//g;
        $output=$output.$typeProperties."Property ".$properties;
      }
    }
    if (($listeEnumeration == 1) && (/(^\s*\bend\b\s*)/))
    {
      $listeEnumeration = 0;
      $output=$output."};";
    }
    if (($listeEvents == 1) && (/(^\s*\bend\b\s*)/))
    {
      $listeEvents = 0;
      $output=$output."};";
    }
    if (($listeEvents == 1) && (/^\s*([\w\d]*)\s*/))
    {
      $name_event = $1;
      if (!($name_event =~ /^$/))
      {
        $event = $name_event.",";
        $event =~ s/%>/\/\/\//g;
        $event =~ s/%/\/\//g;
        $output=$output.$event;
      }
    }
    if (($listeEnumeration == 1) && (/^\s*([\w\d]*)\s*(\(.*\))?(%>.*)?/))
    {
      $name_enum = $1;
      $val_enum = $2;
      if (!($name_enum =~ /^$/))
      {
        if (!($val_enum =~ /^$/))
        {
          $enum = "$name_enum=$val_enum,";
          $enum =~ s/%>/\/\/\//g;
          $enum =~ s/%/\/\//g;
          $output=$output.$enum;
        }
        else
        {
          $enum = "$name_enum,";
          $enum =~ s/%>/\/\/\//g;
          $enum =~ s/%/\/\//g;
          $output=$output.$enum;
        }
      }
    }
    if (/(^\s*function)\s*([\] \w\d,_\[]+=)?\s*([.\w\d_-]*)\s*\(?([\w\d\s,~]*)\)?(%?.*)/)
    {
      $functionKeyWord = $1;
      $functionName = $3;
      if ($functionName ne "delete") {
        $arguments = $4;
        if ($inClass == 0)
        {
          $output = $declTypeDef.$output;
          $declTypeDef = "";
        }
        $arguments =~ s/,/,in /g;
        $arguments =~ s/~/ignoredArg/g;
        $arguments = "in $arguments";
        if ($arguments =~ /^in $/)
        {
          $arguments = "";
        }
        $ligne = "$methodAttribute $functionKeyWord $functionName($arguments);"; 
        $output=$output.$ligne;
      }
    }
    # Signature of functions in abstract methods
    elsif ((/^\s*([\] \w\d,_\[]+=)?\s*([.\w\d_-]+)\s*\(?([\w\d\s,~]*)\)?(%?.*)/) & ($inAbstractMethodBlock == 1) )
    {
      $functionName = $2;
      if ($functionName ne "delete") {
        $arguments = $3;
        $arguments =~ s/,/,in /g;
        $arguments =~ s/~/ignoredArg/g;
        $arguments = "in $arguments";
        if ($arguments =~ /^in $/)
        {
          $arguments = "";
        }
        $ligne = "$methodAttribute $functionKeyWord $functionName($arguments);";
        $output=$output.$ligne;
      }
    }
    # inheritance for classes
    if (/(^\s*classdef)\s*(\s*\([\{\}\?\w,=\s]+\s*\))?\s*([\w\d_]+)\s*<?\s*([\s\w\d._&]+)?(.*)/) 
    {
      $className = $3;
      $classInheritance = $4;
      $classAttributes = $2;
      if (!($classInheritance =~ /^$/))
      {
        $classInheritance =~ s/&/,public /g;
        $classDef = "class ".$className.":public $classInheritance";
      }
      else
      {
        $classDef = "class ".$className;
      }
      $output=$output.$classDef;
      $output=$output."{";
      $output=$output.$declTypeDef;
      $output=$output."public:\n";
      $inClass = 1;
    }
    if (/(^\s*properties)\s*(\s*\([\w,=\s]+\s*\))?(.*)/)
    {
      $listeProperties = 1;
      $propertiesAttributes = $2;
      $typeProperties = "public:\n";
      if (lc($propertiesAttributes) =~ /(access\s*=\s*private)/)
      {
        $typeProperties = "private:\n"
      }
      elsif (lc($propertiesAttributes) =~ /(access\s*=\s*public)/)
      {
        $typeProperties = "public:\n"
      }
      elsif (lc($propertiesAttributes) =~ /(access\s*=\s*protected)/)
      {
        $typeProperties = "protected:\n"
      }
      if ((lc($propertiesAttributes) =~ /(constant\s*=\s*false)/) || (lc($propertiesAttributes) =~ /(~constant)/))
      {
      }
      elsif (lc($propertiesAttributes) =~ /(constant(\s*=\s*true\s*)?)/)
      {
        $typeProperties = $typeProperties." Constant ";
      }
    }
    if (/(^\s*enumeration)\s*(.*)/)
    {
      $listeEnumeration = 1;
      $output=$output."public:\nenum ".$className." {";
    }
    if (/(^\s*events)\s*(.*)/)
    {
      $listeEvents = 1;
      $output=$output."public:\nenum Events {";
    }
    if (/(^\s*methods)\s*(\s*\([\w,=\s]+\s*\))?(.*)/)
    {
      $methodAttribute = "public:\n";
      $methodsAttributes = $2;
      if (lc($methodsAttributes) =~ /(access\s*=\s*private)/)
      {
        $methodAttribute = "private:\n"
      }
      elsif (lc($methodsAttributes) =~ /(access\s*=\s*protected)/)
      {
        $methodAttribute = "protected:\n"
      }
      elsif (lc($methodsAttributes) =~ /(access\s*=\s*public)/)
      {
        $methodAttribute = "public:\n"
      }
      if (lc($methodsAttributes) =~ /(abstract(\s*=\s*true\s*)?)/)
      {
        $inAbstractMethodBlock = 1;
        $methodAttribute = $methodAttribute." virtual ";
      }
      if ((lc($methodsAttributes) =~ /(static\s*=\s*false)/) || (lc($methodsAttributes) =~ /(~static)/))
      {
      }
      elsif (lc($methodsAttributes) =~ /(static(\s*=\s*true\s*)?)/)
      {
        $methodAttribute = $methodAttribute." static";
      }
    }
    $output=$output."\n";
  }
  close $in;
}
$output=$output."};\n";
print $output;
