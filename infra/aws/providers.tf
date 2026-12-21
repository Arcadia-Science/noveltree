provider "aws" {
  region              = var.region
  allowed_account_ids = [var.account_id]

  # No default_tags: they would add tags to the imported resources and turn
  # "describe what exists" into a change.
}
