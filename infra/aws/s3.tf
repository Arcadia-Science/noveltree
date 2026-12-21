# Bucket-level settings of arcadia-noveltree. Objects are not managed here.

resource "aws_s3_bucket" "noveltree" {
  bucket = "arcadia-noveltree"

  lifecycle {
    prevent_destroy = true
  }
}

resource "aws_s3_bucket_versioning" "noveltree" {
  bucket = aws_s3_bucket.noveltree.id

  versioning_configuration {
    status = "Enabled"
  }
}

resource "aws_s3_bucket_server_side_encryption_configuration" "noveltree" {
  bucket = aws_s3_bucket.noveltree.id

  rule {
    bucket_key_enabled       = true
    blocked_encryption_types = ["SSE-C"]

    apply_server_side_encryption_by_default {
      sse_algorithm = "AES256"
    }
  }
}

resource "aws_s3_bucket_public_access_block" "noveltree" {
  bucket                  = aws_s3_bucket.noveltree.id
  block_public_acls       = true
  block_public_policy     = true
  ignore_public_acls      = true
  restrict_public_buckets = true
}

resource "aws_s3_bucket_ownership_controls" "noveltree" {
  bucket = aws_s3_bucket.noveltree.id

  rule {
    object_ownership = "BucketOwnerEnforced"
  }
}
