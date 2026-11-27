-- Register a transcript attribute, not a new column. Use the generated ID.
-- Sequential reruns are safe and do not replace an existing definition.
INSERT INTO attrib_type (code, name, description)
SELECT 'LEAP_version', 'LEAP run identifier',
       'Identifier of the LEAP run that generated this extended transcript version.'
FROM (SELECT 1 AS singleton) AS seed
LEFT JOIN attrib_type AS existing_type
    ON existing_type.code = 'LEAP_version'
WHERE existing_type.attrib_type_id IS NULL;
