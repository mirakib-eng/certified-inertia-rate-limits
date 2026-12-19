function s = tf_text(tf, sTrue, sFalse)
%TF_TEXT  Return sTrue if tf is true, otherwise sFalse.

if tf
    s = sTrue;
else
    s = sFalse;
end
end
