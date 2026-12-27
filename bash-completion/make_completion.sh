#!/bin/bash
# Embeds mmvii-completion.py in the completion files of bash and zsh, generated from their templates

cd "$(dirname "$0")" || exit 1

VARNAME='_MMVII_COMPLETION_PYTHON'
REPLACE='${'${VARNAME}'})"'

for name in mmvii-completion mmvii-completion.zsh ; do
    sed -e'/< *'${REPLACE}'/a\EOT\n)"' $name.template | sed -e'/< *'${REPLACE}'/rmmvii-completion.py' -e's/< *'${REPLACE}'.*/<<'"'"EOT"'"'/'  -e '/'${VARNAME}'/d' >  $name
done
